from common import *
import operator
streams={}
remove=set(next(r['excluded'] for r in rows('code/probes.tsv') if r['task']==i).split(','))
assert remove<=set(ids) and t not in remove
out=dict(locus=a['locus'],rsid=t,n=n,N=N,source_ld=m['ld_sha256'],source_z=sha(d/'finemap/input.z'),target_MAC=mac[t],qc_hash=sha(d/'ld.variant_qc.tsv'),filtered={})
for b in ("probe",):
    idx=[j for j,k in enumerate(ids) if k not in remove]
    dst=sub(b)
    dst.mkdir()
    with (dst/'input.z').open('xb') as f:
        f.write(z[0])
        f.writelines(z[j+1] for j in idx)
    streams[b]=(operator.itemgetter(*idx),(dst/'ld.ld').open('xb'),hashlib.sha256())
    out['filtered'][b]=dict(n=len(idx),removed=n-len(idx),z=sha(dst/'input.z'))
h=hashlib.sha256()
with (d/'ld.ld').open('rb') as f:
    for j,line in enumerate(f):
        h.update(line)
        if ids[j] in remove:continue
        chunks=line.split()
        assert len(chunks)==n and float(chunks[j])==1
        for b,(extract,stream,h2) in streams.items():
            if ids[j] not in remove:
                data=b' '.join(extract(chunks))+b'\n'
                h2.update(data)
                stream.write(data)
assert j+1==n and h.hexdigest()==m['ld_sha256']
for b,(_,stream,h2) in streams.items():
    stream.close()
    out['filtered'][b]['ld']=h2.hexdigest()
    (sub(b)/'hashes').write_text(h2.hexdigest()+'  ld.ld\n'+out['filtered'][b]['z']+'  input.z\n')
out['excluded']=sorted(remove)
save('probe',out)
print(out)
