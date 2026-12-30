from pathlib import Path
import sys,json,csv,math
task=sys.argv[1]
a=next(r for r in csv.DictReader(open('code/panel.tsv'),delimiter='\t') if r['task']==task)
d=Path(a['source'])
rows=[]
for where,folder in [('base',d/'finemap'),('repeat',Path('out')/(task+'.k10')),('higher',Path('out')/(task+'.k15'))]:
    stat=dict(configurations=0,negative_h2=0,sd_missing=0,nonfinite_logbf=0,nonfinite_h2=0,flag_mass=0.,highest_flag_p=0.,warning_examples=[])
    with (folder/'output.config').open() as f:
        names=f.readline().split()
        for line in f:
            if not line.strip():continue
            r=dict(zip(names,line.split()))
            stat['configurations']+=1
            def val(s):
                try:return float(s)
                except ValueError:return float('nan')
            flags=dict(negative_h2=val(r['h2'])<0,sd_missing=any(not math.isfinite(val(s)) for s in r['sd'].split(',')),nonfinite_logbf=not math.isfinite(val(r['log10bf'])),nonfinite_h2=not math.isfinite(val(r['h2'])))
            if any(flags.values()):
                for k in flags:stat[k]+=int(flags[k])
                stat['flag_mass']+=float(r['prob'])
                stat['highest_flag_p']=max(stat['highest_flag_p'],float(r['prob']))
                if len(stat['warning_examples'])<2:stat['warning_examples'].append([r['rank'],r['config']])
    assert stat['configurations']>0
    rows.append(dict(locus_id=a['locus'],run=where,**stat))
with open('small/'+task+'.config.json','x') as f:json.dump(rows,f)
print(a['locus'],[r['flag_mass'] for r in rows])
