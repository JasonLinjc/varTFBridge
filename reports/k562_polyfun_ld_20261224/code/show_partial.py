import json,sys
r=json.load(open(f'small/{sys.argv[1]}.partial3.json'));print('missing',r['missing'])
for x in r['runs']:
    print(x['run'],'n',x['n'],'pip',x['pip'],'proxy',x['proxy_pip'],'CS',x['CS'],'lead',x['lead'],'|',x['status'],'mode',x.get('mode'),'cap',x.get('cap_mass'),'conv',x.get('reported_convergence',x.get('converged')),'neg',x.get('negative_h2'),'sd',x.get('invalid_sd'),'flag',x.get('flag_mass'),x.get('first_bad'),'W',x.get('warnings'),'iter',x.get('iterations'),'ncs',x.get('credible_sets'),'edge',x.get('boundary_review'))
for x in r['pairs']:print([x[k] for k in('run1','run2','comparison','delta','set_jaccard','flip','worst','worst_delta','n_delta_ge01')])
for m in r['members']:print(m['rsid'],m['z'],m['uk_r'],m['pf_r'],{k[:-4]:v for k,v in m.items() if k.endswith('_pip') and k.startswith(('su.','fm.region.'))})
