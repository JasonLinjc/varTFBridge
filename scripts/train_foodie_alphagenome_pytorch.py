#!/usr/bin/env python3
"""Train a masked FOODIE head on frozen AlphaGenome PyTorch embeddings.

This is deliberately a linear-probe first experiment.  The AlphaGenome trunk
is frozen and only a 21-track (or selected-cell) binary head is optimized.  At
128-bp resolution, loss is evaluated only where the corresponding cell line
has an NDR or a positive footprint call.
"""

from __future__ import annotations

import argparse
import csv
import json
import random
from pathlib import Path
from typing import Sequence

import numpy as np
import torch
from torch import nn
from torch.utils.data import DataLoader, Dataset

from foodie_alphagenome_dataset import (
    FoodieTrack,
    FoodieTrackIndex,
    load_interval_arrays,
    read_fai,
    read_windows,
)


def load_track_index(
    tracks_tsv: str | Path,
    chromosome_sizes: dict[str, int],
) -> FoodieTrackIndex:
    tracks: list[FoodieTrack] = []
    tracks_tsv = Path(tracks_tsv)
    with tracks_tsv.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"cell", "footprints", "ndr"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"{tracks_tsv} must contain columns {sorted(required)}")
        for row in reader:
            footprint_path = Path(row["footprints"])
            ndr_path = Path(row["ndr"])
            if not footprint_path.is_absolute():
                footprint_path = tracks_tsv.parent / footprint_path
            if not ndr_path.is_absolute():
                ndr_path = tracks_tsv.parent / ndr_path
            tracks.append(
                FoodieTrack(
                    cell=row["cell"],
                    footprints=load_interval_arrays(footprint_path, chromosome_sizes),
                    ndrs=load_interval_arrays(ndr_path, chromosome_sizes),
                )
            )
    return FoodieTrackIndex(tracks)


def sequence_to_onehot(sequence: str) -> np.ndarray:
    """Encode A/C/G/T as four channels and all other bases as zeros."""
    lookup = np.zeros((256, 4), dtype=np.float32)
    for index, base in enumerate(b"ACGT"):
        lookup[base, index] = 1.0
        lookup[ord(chr(base).lower()), index] = 1.0
    encoded = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
    return lookup[encoded]


class FoodieWindowDataset(Dataset):
    """Load reference sequence plus masked FOODIE labels for fixed windows."""

    def __init__(
        self,
        genome_fasta: str | Path,
        windows_bed: str | Path,
        track_index: FoodieTrackIndex,
        bin_size: int = 128,
        min_ndr_overlap_bp: int = 32,
        reverse_complement_probability: float = 0.0,
    ):
        self.genome_fasta = str(genome_fasta)
        self.windows = read_windows(windows_bed)
        self.track_index = track_index
        self.bin_size = bin_size
        self.min_ndr_overlap_bp = min_ndr_overlap_bp
        self.reverse_complement_probability = reverse_complement_probability
        self._fasta = None
        if not self.windows:
            raise ValueError(f"No windows found in {windows_bed}")
        widths = {end - start for _, start, end in self.windows}
        if len(widths) != 1:
            raise ValueError(f"Windows in {windows_bed} do not have a constant width")
        self.sequence_length = next(iter(widths))
        if self.sequence_length % self.bin_size:
            raise ValueError("Window width must be divisible by bin_size")

    def __getstate__(self):
        state = self.__dict__.copy()
        state["_fasta"] = None
        return state

    def _get_fasta(self):
        if self._fasta is None:
            from pyfaidx import Fasta

            self._fasta = Fasta(self.genome_fasta, as_raw=True, sequence_always_upper=True)
        return self._fasta

    def labels(self, index: int) -> tuple[np.ndarray, np.ndarray]:
        chrom, start, end = self.windows[index]
        return self.track_index.rasterize(
            chrom,
            start,
            end,
            bin_size=self.bin_size,
            min_ndr_overlap_bp=self.min_ndr_overlap_bp,
        )

    def __len__(self) -> int:
        return len(self.windows)

    def __getitem__(self, index: int):
        chrom, start, end = self.windows[index]
        sequence = str(self._get_fasta()[chrom][start:end])
        if len(sequence) != end - start:
            raise ValueError(
                f"Reference fetch returned the wrong length for {chrom}:{start}-{end}"
            )
        onehot = sequence_to_onehot(sequence)
        targets, masks = self.labels(index)

        if random.random() < self.reverse_complement_probability:
            onehot = onehot[::-1][:, [3, 2, 1, 0]].copy()
            targets = targets[::-1].copy()
            masks = masks[::-1].copy()

        return (
            torch.from_numpy(onehot),
            torch.from_numpy(targets),
            torch.from_numpy(masks),
        )


def estimate_pos_weight(
    dataset: FoodieWindowDataset,
    maximum_windows: int | None,
) -> tuple[torch.Tensor, np.ndarray, np.ndarray]:
    """Estimate per-track class weights without reading reference sequence."""
    if maximum_windows is None or maximum_windows >= len(dataset):
        indices: Sequence[int] = range(len(dataset))
    else:
        indices = np.linspace(0, len(dataset) - 1, maximum_windows, dtype=int).tolist()
    positives = np.zeros(len(dataset.track_index.tracks), dtype=np.int64)
    eligible = np.zeros_like(positives)
    for index in indices:
        targets, masks = dataset.labels(index)
        positives += (targets * masks).sum(axis=0).astype(np.int64)
        eligible += masks.sum(axis=0).astype(np.int64)
    negatives = eligible - positives
    if np.any(positives == 0):
        cells = [
            dataset.track_index.track_names[index]
            for index in np.flatnonzero(positives == 0)
        ]
        raise ValueError(f"No positive training bins found for: {', '.join(cells)}")
    weights = np.clip(negatives / positives, 0.25, 50.0).astype(np.float32)
    return torch.from_numpy(weights), positives, negatives


def masked_bce_loss(
    logits: torch.Tensor,
    targets: torch.Tensor,
    masks: torch.Tensor,
    pos_weight: torch.Tensor,
) -> torch.Tensor:
    losses = torch.nn.functional.binary_cross_entropy_with_logits(
        logits,
        targets,
        reduction="none",
        pos_weight=pos_weight,
    )
    denominator = masks.sum().clamp_min(1.0)
    return (losses * masks).sum() / denominator


class BinnedBinaryMetrics:
    """Streaming approximate AUROC/AUPRC using probability histograms."""

    def __init__(self, n_tracks: int, n_bins: int = 1000):
        self.n_bins = n_bins
        self.positive = np.zeros((n_tracks, n_bins), dtype=np.int64)
        self.negative = np.zeros_like(self.positive)

    def update(
        self,
        logits: torch.Tensor,
        targets: torch.Tensor,
        masks: torch.Tensor,
    ) -> None:
        probabilities = torch.sigmoid(logits).detach().float().cpu().numpy()
        targets_np = targets.detach().cpu().numpy().astype(bool)
        masks_np = masks.detach().cpu().numpy().astype(bool)
        for track in range(probabilities.shape[-1]):
            eligible = masks_np[..., track]
            if not eligible.any():
                continue
            bins = np.minimum(
                (probabilities[..., track][eligible] * self.n_bins).astype(np.int64),
                self.n_bins - 1,
            )
            labels = targets_np[..., track][eligible]
            self.positive[track] += np.bincount(
                bins[labels], minlength=self.n_bins
            )
            self.negative[track] += np.bincount(
                bins[~labels], minlength=self.n_bins
            )

    def compute(self, track_names: Sequence[str]) -> list[dict[str, float | int | str]]:
        records = []
        for track, name in enumerate(track_names):
            positive = self.positive[track, ::-1]
            negative = self.negative[track, ::-1]
            total_positive = int(positive.sum())
            total_negative = int(negative.sum())
            if total_positive == 0 or total_negative == 0:
                auprc = float("nan")
                auroc = float("nan")
            else:
                tp = np.cumsum(positive)
                fp = np.cumsum(negative)
                recall = tp / total_positive
                precision = tp / np.maximum(tp + fp, 1)
                previous_recall = np.concatenate(([0.0], recall[:-1]))
                auprc = float(np.sum((recall - previous_recall) * precision))
                tpr = np.concatenate(([0.0], recall))
                fpr = np.concatenate(([0.0], fp / total_negative))
                auroc = float(
                    np.sum(np.diff(fpr) * (tpr[1:] + tpr[:-1]) / 2.0)
                )

            threshold_index = self.n_bins // 2
            tp_05 = int(self.positive[track, threshold_index:].sum())
            fp_05 = int(self.negative[track, threshold_index:].sum())
            fn_05 = total_positive - tp_05
            precision_05 = tp_05 / max(tp_05 + fp_05, 1)
            recall_05 = tp_05 / max(tp_05 + fn_05, 1)
            records.append(
                {
                    "cell": name,
                    "positive_bins": total_positive,
                    "negative_bins": total_negative,
                    "auprc": auprc,
                    "auroc": auroc,
                    "precision_at_0.5": precision_05,
                    "recall_at_0.5": recall_05,
                }
            )
        return records


def make_loader(
    dataset: Dataset,
    batch_size: int,
    shuffle: bool,
    num_workers: int,
) -> DataLoader:
    return DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=shuffle,
        num_workers=num_workers,
        pin_memory=torch.cuda.is_available(),
        persistent_workers=num_workers > 0,
    )


def encode(backbone: nn.Module, sequence: torch.Tensor, use_amp: bool) -> torch.Tensor:
    device_type = sequence.device.type
    amp_enabled = use_amp and device_type == "cuda"
    organism_index = torch.zeros(
        sequence.shape[0], dtype=torch.long, device=sequence.device
    )
    with torch.no_grad(), torch.autocast(
        device_type=device_type,
        dtype=torch.bfloat16,
        enabled=amp_enabled,
    ):
        embeddings = backbone.encode(
            sequence, organism_index=organism_index, resolutions=(128,)
        )
    return embeddings["embeddings_128bp"].float()


def evaluate(
    backbone: nn.Module,
    head: nn.Module,
    loader: DataLoader,
    device: torch.device,
    pos_weight: torch.Tensor,
    track_names: Sequence[str],
    use_amp: bool,
    max_batches: int | None = None,
) -> tuple[float, list[dict[str, float | int | str]]]:
    head.eval()
    metrics = BinnedBinaryMetrics(len(track_names))
    loss_sum = 0.0
    batches = 0
    for sequence, targets, masks in loader:
        sequence = sequence.to(device, non_blocking=True)
        targets = targets.to(device, non_blocking=True)
        masks = masks.to(device, non_blocking=True)
        if not torch.any(masks):
            continue
        embeddings = encode(backbone, sequence, use_amp)
        logits = head(embeddings)
        if logits.shape != targets.shape:
            raise ValueError(
                f"Head/target shape mismatch: {tuple(logits.shape)} vs {tuple(targets.shape)}"
            )
        loss = masked_bce_loss(logits, targets, masks, pos_weight)
        loss_sum += float(loss.item())
        batches += 1
        metrics.update(logits, targets, masks)
        if max_batches is not None and batches >= max_batches:
            break
    if batches == 0:
        raise ValueError("Evaluation split contained no eligible FOODIE bins")
    return loss_sum / batches, metrics.compute(track_names)


def write_metrics(path: Path, records: list[dict[str, object]]) -> None:
    if not records:
        return
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir", type=Path, default=Path("data/foodie_alphagenome_pytorch")
    )
    parser.add_argument("--genome", type=Path, default=Path("data/reference/hg38.fa"))
    parser.add_argument("--pretrained-weights", type=Path, required=True)
    parser.add_argument(
        "--output-dir", type=Path, default=Path("results/foodie_alphagenome_pytorch")
    )
    parser.add_argument("--epochs", type=int, default=10)
    parser.add_argument("--batch-size", type=int, default=1)
    parser.add_argument("--learning-rate", type=float, default=1e-3)
    parser.add_argument("--weight-decay", type=float, default=1e-4)
    parser.add_argument("--dropout", type=float, default=0.0)
    parser.add_argument("--min-ndr-overlap-bp", type=int, default=32)
    parser.add_argument("--class-weight-windows", type=int, default=2_000)
    parser.add_argument("--num-workers", type=int, default=2)
    parser.add_argument("--gradient-clip", type=float, default=1.0)
    parser.add_argument("--reverse-complement-probability", type=float, default=0.5)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--no-amp", action="store_true")
    parser.add_argument(
        "--max-train-batches",
        type=int,
        help="Development-only cap on training batches per epoch.",
    )
    parser.add_argument(
        "--max-eval-batches",
        type=int,
        help="Development-only cap on validation and test batches.",
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    if args.epochs <= 0 or args.batch_size <= 0:
        raise ValueError("--epochs and --batch-size must be positive")
    if args.max_train_batches is not None and args.max_train_batches <= 0:
        raise ValueError("--max-train-batches must be positive")
    if args.max_eval_batches is not None and args.max_eval_batches <= 0:
        raise ValueError("--max-eval-batches must be positive")
    if not 0.0 <= args.reverse_complement_probability <= 1.0:
        raise ValueError("--reverse-complement-probability must be between 0 and 1")

    random.seed(args.seed)
    np.random.seed(args.seed)
    torch.manual_seed(args.seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(args.seed)

    genome_fai = Path(f"{args.genome}.fai")
    chromosome_sizes = read_fai(genome_fai)
    track_index = load_track_index(args.data_dir / "tracks.tsv", chromosome_sizes)
    common = {
        "genome_fasta": args.genome,
        "track_index": track_index,
        "bin_size": 128,
        "min_ndr_overlap_bp": args.min_ndr_overlap_bp,
    }
    train_dataset = FoodieWindowDataset(
        windows_bed=args.data_dir / "train.bed",
        reverse_complement_probability=args.reverse_complement_probability,
        **common,
    )
    val_dataset = FoodieWindowDataset(windows_bed=args.data_dir / "val.bed", **common)
    test_dataset = FoodieWindowDataset(windows_bed=args.data_dir / "test.bed", **common)
    if not (
        train_dataset.sequence_length
        == val_dataset.sequence_length
        == test_dataset.sequence_length
    ):
        raise ValueError("Train, validation, and test windows have different lengths")

    pos_weight_cpu, positives, negatives = estimate_pos_weight(
        train_dataset, args.class_weight_windows
    )
    print("Training label balance:")
    for cell, positive, negative, weight in zip(
        track_index.track_names, positives, negatives, pos_weight_cpu.tolist()
    ):
        print(
            f"  {cell}: positive={positive:,} negative={negative:,} "
            f"pos_weight={weight:.3f}"
        )

    import alphagenome_pytorch
    from alphagenome_pytorch import AlphaGenome
    from alphagenome_pytorch.extensions.finetuning.transfer import (
        load_trunk,
        remove_all_heads,
    )

    device = torch.device(args.device)
    # The original prediction heads are not used by this experiment. Removing
    # them before device transfer avoids carrying randomly initialized head
    # parameters on the GPU after load_trunk(exclude_heads=True).
    backbone = remove_all_heads(AlphaGenome())
    backbone = load_trunk(backbone, str(args.pretrained_weights))
    backbone.to(device)
    backbone.requires_grad_(False)
    backbone.eval()

    embedding_dim = 3072
    head_layers: list[nn.Module] = []
    if args.dropout > 0:
        head_layers.append(nn.Dropout(args.dropout))
    head_layers.append(nn.Linear(embedding_dim, len(track_index.track_names)))
    head = nn.Sequential(*head_layers).to(device)
    optimizer = torch.optim.AdamW(
        head.parameters(), lr=args.learning_rate, weight_decay=args.weight_decay
    )
    pos_weight = pos_weight_cpu.to(device)

    train_loader = make_loader(
        train_dataset, args.batch_size, shuffle=True, num_workers=args.num_workers
    )
    val_loader = make_loader(
        val_dataset, args.batch_size, shuffle=False, num_workers=args.num_workers
    )
    test_loader = make_loader(
        test_dataset, args.batch_size, shuffle=False, num_workers=args.num_workers
    )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    configuration = vars(args).copy()
    configuration.update(
        {
            "data_dir": str(args.data_dir),
            "genome": str(args.genome),
            "pretrained_weights": str(args.pretrained_weights),
            "output_dir": str(args.output_dir),
            "track_names": track_index.track_names,
            "sequence_length": train_dataset.sequence_length,
            "embedding_resolution": 128,
            "embedding_dim": embedding_dim,
            "alphagenome_pytorch_version": alphagenome_pytorch.__version__,
            "torch_version": torch.__version__,
        }
    )
    with (args.output_dir / "config.json").open("w") as handle:
        json.dump(configuration, handle, indent=2)
        handle.write("\n")

    best_val_loss = float("inf")
    history_path = args.output_dir / "history.jsonl"
    for epoch in range(1, args.epochs + 1):
        head.train()
        train_loss_sum = 0.0
        train_batches = 0
        for sequence, targets, masks in train_loader:
            sequence = sequence.to(device, non_blocking=True)
            targets = targets.to(device, non_blocking=True)
            masks = masks.to(device, non_blocking=True)
            if not torch.any(masks):
                continue
            embeddings = encode(backbone, sequence, not args.no_amp)
            logits = head(embeddings)
            loss = masked_bce_loss(logits, targets, masks, pos_weight)

            optimizer.zero_grad(set_to_none=True)
            loss.backward()
            if args.gradient_clip > 0:
                torch.nn.utils.clip_grad_norm_(head.parameters(), args.gradient_clip)
            optimizer.step()
            train_loss_sum += float(loss.item())
            train_batches += 1
            if (
                args.max_train_batches is not None
                and train_batches >= args.max_train_batches
            ):
                break

        if train_batches == 0:
            raise ValueError("Training split contained no eligible FOODIE bins")
        train_loss = train_loss_sum / train_batches
        val_loss, val_metrics = evaluate(
            backbone,
            head,
            val_loader,
            device,
            pos_weight,
            track_index.track_names,
            not args.no_amp,
            args.max_eval_batches,
        )
        mean_auprc = float(np.nanmean([float(row["auprc"]) for row in val_metrics]))
        summary = {
            "epoch": epoch,
            "train_loss": train_loss,
            "val_loss": val_loss,
            "val_mean_auprc": mean_auprc,
        }
        with history_path.open("a") as handle:
            handle.write(json.dumps(summary) + "\n")
        write_metrics(args.output_dir / f"val_metrics_epoch{epoch}.csv", val_metrics)
        print(
            f"epoch={epoch} train_loss={train_loss:.6f} "
            f"val_loss={val_loss:.6f} val_mean_auprc={mean_auprc:.4f}"
        )

        if val_loss < best_val_loss:
            best_val_loss = val_loss
            torch.save(
                {
                    "head_state_dict": head.state_dict(),
                    "track_names": track_index.track_names,
                    "sequence_length": train_dataset.sequence_length,
                    "bin_size": 128,
                    "min_ndr_overlap_bp": args.min_ndr_overlap_bp,
                    "pos_weight": pos_weight_cpu,
                    "epoch": epoch,
                    "val_loss": val_loss,
                },
                args.output_dir / "best_foodie_head.pt",
            )

    best = torch.load(args.output_dir / "best_foodie_head.pt", map_location=device)
    head.load_state_dict(best["head_state_dict"])
    test_loss, test_metrics = evaluate(
        backbone,
        head,
        test_loader,
        device,
        pos_weight,
        track_index.track_names,
        not args.no_amp,
        args.max_eval_batches,
    )
    write_metrics(args.output_dir / "test_metrics.csv", test_metrics)
    with (args.output_dir / "test_summary.json").open("w") as handle:
        json.dump(
            {
                "selected_epoch": best["epoch"],
                "selected_val_loss": best["val_loss"],
                "test_loss": test_loss,
                "test_mean_auprc": float(
                    np.nanmean([float(row["auprc"]) for row in test_metrics])
                ),
            },
            handle,
            indent=2,
        )
        handle.write("\n")
    print(f"Final test loss: {test_loss:.6f}")


if __name__ == "__main__":
    main()
