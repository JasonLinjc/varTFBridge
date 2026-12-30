"""Tests for the accessibility/AlphaGenome TF ChIP consensus roles."""

from pathlib import Path
import sys

import pandas as pd


SCRIPTS_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS_DIR))

from integrate_k562_sequence_oracle_consensus import (  # noqa: E402
    ALPHAGENOME_HISTONE_MARKS,
    summarize_alphagenome,
    summarize_alphagenome_accessibility,
    summarize_alphagenome_histones,
)
from integrate_new_foodie_alphagenome import (  # noqa: E402
    EPIGENOMIC_OUTPUTS,
    summarize_epigenomic,
)


def test_alphagenome_epigenomic_tracks_do_not_vote():
    row = pd.Series(
        {
            "alphag_ATAC_raw": 2.0,
            "alphag_ATAC_quantile": 1.0,
            "alphag_DNASE_raw": 2.0,
            "alphag_DNASE_quantile": 1.0,
            "alphag_H3K27ac_raw": 2.0,
            "alphag_H3K27ac_quantile": 1.0,
            "alphag_motif_tf_raw": float("nan"),
            "alphag_motif_tf_quantile": float("nan"),
        }
    )

    result = summarize_alphagenome(row, threshold=0.95)

    assert result["chip_available"] is False
    assert result["high_confidence"] is False
    assert result["vote_direction"] == "neutral"


def test_motif_matched_alphagenome_chip_is_the_only_vote():
    row = pd.Series(
        {
            "alphag_ATAC_raw": 2.0,
            "alphag_ATAC_quantile": 1.0,
            "alphag_DNASE_raw": 2.0,
            "alphag_DNASE_quantile": 1.0,
            "alphag_H3K27ac_raw": 2.0,
            "alphag_H3K27ac_quantile": 1.0,
            "alphag_motif_tf_raw": -0.8,
            "alphag_motif_tf_quantile": -0.99,
        }
    )

    result = summarize_alphagenome(row, threshold=0.95)

    assert result["chip_available"] is True
    assert result["high_confidence"] is True
    assert result["vote_direction"] == "loss"
    assert result["vote_q"] == 0.99
    assert result["high_tracks"] == "motif_TF_CHIP"


def test_alphagenome_accessibility_combines_only_atac_and_dnase():
    row = pd.Series(
        {
            "alphag_ATAC_raw": -0.4,
            "alphag_ATAC_quantile": -0.97,
            "alphag_DNASE_raw": -0.6,
            "alphag_DNASE_quantile": -0.99,
            "alphag_H3K27ac_raw": 2.0,
            "alphag_H3K27ac_quantile": 1.0,
        }
    )

    result = summarize_alphagenome_accessibility(row, threshold=0.95)

    assert result["high_confidence"] is True
    assert result["vote_direction"] == "loss"
    assert result["n_high_tracks"] == 2
    assert result["high_tracks"] == "ATAC;DNASE"


def test_all_k562_histone_marks_are_summarized():
    values = {}
    for index, mark in enumerate(ALPHAGENOME_HISTONE_MARKS):
        values[f"alphag_{mark}_raw"] = -0.2 if index < 3 else 0.01
        values[f"alphag_{mark}_quantile"] = -0.99 if index < 3 else 0.5

    result = summarize_alphagenome_histones(pd.Series(values), threshold=0.95)

    assert result["n_available_marks"] == len(ALPHAGENOME_HISTONE_MARKS)
    assert result["n_high_marks"] == 3
    assert result["high_marks"] == ";".join(ALPHAGENOME_HISTONE_MARKS[:3])


def test_alphagenome_variant_summary_retains_every_epigenomic_output():
    rows = []
    for selector in EPIGENOMIC_OUTPUTS:
        if ":" in selector:
            output_type, histone_mark = selector.split(":", 1)
        else:
            output_type, histone_mark = selector, ""
        rows.append(
            {
                "rsID": "rsTest",
                "output_type": output_type,
                "histone_mark": histone_mark,
                "variant_scorer": "DIFF_LOG2_SUM",
                "raw_score": -0.2,
                "quantile_score": -0.98,
                "track_name": selector,
            }
        )

    result = summarize_epigenomic(pd.DataFrame(rows), ["rsTest"]).iloc[0]

    for prefix in EPIGENOMIC_OUTPUTS.values():
        assert result[f"{prefix}_raw"] == -0.2
        assert result[f"{prefix}_quantile"] == -0.98
