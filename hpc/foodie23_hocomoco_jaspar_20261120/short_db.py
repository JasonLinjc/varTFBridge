"""Exhaustively test words for JASPAR profiles up to 10 bp, using de Bruijn sequences."""
from collections import defaultdict
from pathlib import Path
import re
s=Path('jaspar.meme').read_text().split('\nMOTIF ')
groups=defaultdict(list)
for b in s[1:]:
    w=int(re.search(r'alength=\s*4\s+w=\s*(\d+)',b)[1])
    if w<=10:groups[w].append(b)
for w,blocks in sorted(groups.items()):
    Path(f'j{w}.meme').write_text(s[0]+'\nMOTIF '+'\nMOTIF '.join(blocks))
    def cycle(t,p):
        if t>w:
            if w%p==0:out.extend(a[1:p+1])
        else:
            a[t]=a[t-p];cycle(t+1,p)
            for x in range(a[t-p]+1,4):
                a[t]=x;cycle(t+1,t)
    a=[0]*(w+1);out=bytearray();cycle(1,1)
    seq=out.translate(bytes.maketrans(bytes([0,1,2,3]),b'ACGT'))
    assert len(seq)==4**w
    seq+=seq[:w-1]
    with open(f'words{w}.fa','wb') as f:
        for i in range(0,4**w,4096):
            f.write(f'>w{w}_{i}\n'.encode()+seq[i:i+4096+w-1]+b'\n')
    print(w,len(blocks))
