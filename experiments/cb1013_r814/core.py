# Fallback/core integration reviewed against the frozen original RNG order.
import importlib.util,json,hashlib,numpy as np

def compare_frozen(actual,expected,path="baseline"):
    if isinstance(expected,dict):
        assert set(actual)==set(expected),(path,"keys")
        for k in expected:compare_frozen(actual[k],expected[k],path+"/"+str(k))
    elif isinstance(expected,list):
        assert len(actual)==len(expected),(path,"length")
        for i,(a,e) in enumerate(zip(actual,expected)):compare_frozen(a,e,path+"/"+str(i))
    elif isinstance(expected,(int,float)) and not isinstance(expected,bool):
        assert np.isclose(actual,expected,rtol=1e-9,atol=1e-12),(path,actual,expected)
    else:assert actual==expected,(path,actual,expected)


def run_variant(root,drop=None,smoke=False):
    spec=importlib.util.spec_from_file_location('frozen_shape',root/'original_module.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    cfg=json.loads((root/'config.json').read_text());raw=json.loads((root/'profiles.json').read_text());gs=json.loads((root/'groups.json').read_text());old=json.loads((root/'archived.json').read_text())
    assert cfg['targetID'] in gs[cfg['targetGroup']] and sum(cfg['targetID'] in ns for ns in gs.values())==1
    if drop is not None:assert drop==cfg['targetID'],'only the configured targetID may be dropped'
    groups={tuple(g.split('|')):[n for n in names if n!=drop] for g,names in gs.items()}
    assert len(groups)==21 and all(len(ns)>=8 for ns in groups.values())
    res={n:{'curves':{k:v.tolist() for k,v in m.segments(np.array(v['profile'],float)).items()},'dims':v['dims']} for n,v in raw.items() if n!=drop}
    assert {n for ns in groups.values() for n in ns}<=set(res),'profiles.json and groups.json disagree'
    B=20 if smoke else 2000;rng=np.random.default_rng(20261006)
    tables=m.group_tables([],res,B,rng,groups)
    # Preserve H1 RNG consumption exactly; do not substitute any original H1 result.
    for t in tables.values():
        if t['n']<15:continue
        a=np.asarray(t['dev']['rim']);b=np.asarray(t['dev']['base'])
        for _ in range(B):
            i=rng.integers(0,len(a),len(a));np.log(np.median(a[i])/np.median(b[i]))
    pairs=m.contrasts([],res,groups,tables,B,rng);assert len(pairs)==38
    by={}
    for g in groups:by.setdefault(g[0],[]).append(g)
    diffs={}
    for cls,gl in by.items():
        names=[n for g in gl for n in groups[g]];feats=[m.efd(m.section_outline(np.asarray(res[n]['curves']['profile']))) for n in names]
        Z,k=m.dgroup_dispersion(feats,None);zmap=dict(zip(names,Z))
        for i,g1 in enumerate(sorted(gl)):
            for g2 in sorted(gl)[i+1:]:
                A=np.array([zmap[n] for n in groups[g1]]);C=np.array([zmap[n] for n in groups[g2]])
                def f(z):return float(np.mean(np.linalg.norm(z-z.mean(0),axis=1)))
                st=[f(A[rng.integers(0,len(A),len(A))])-f(C[rng.integers(0,len(C),len(C))]) for _ in range(B)]
                diffs[(cls,g1[1],g2[1])]=[f(A)-f(C),float(np.percentile(st,2.5)),float(np.percentile(st,97.5))]
    for p in pairs:p['diff']['dgroup']=diffs[(p['cls'],p['g1'],p['g2'])]
    sig,conv=m.separation(pairs,diffs)
    match=[]
    if drop is None:
        for g,t in tables.items():
            for kind in ('casi','cv'):
                for key,values in t[kind].items():
                    assert np.isclose(values[0],old['M1_tables'][g][kind][key][0],rtol=1e-9,atol=1e-10),(g,kind,key)
        if not smoke:
            compare_frozen({g:{k:v for k,v in t.items() if k!='dev'} for g,t in tables.items()},old['M1_tables'],'M1_tables')
            compare_frozen(pairs,old['M2']['pairs'],'M2/pairs')
            compare_frozen(json.loads(json.dumps(sig)),old['M2']['H2_separation_pairs'],'H2')
            compare_frozen(json.loads(json.dumps(conv)),old['M2']['converse_pairs'],'converse')
        match=['all included M1 CASI and CV point estimates']+([] if smoke else ['all M1 entries, confidence intervals and PCA dimensions','all 38 M2 contrasts including confidence intervals and 114 CASI p/q values','included H2 and converse pairs'])
    return {'original_module_sha256':hashlib.sha256((root/'original_module.py').read_bytes()).hexdigest(),'baseline_comparison_tolerance':{'rtol':1e-9,'atol':1e-12},'removed':drop,'bootstrap':B,'seed':20261006,'M1_tables':{g:{k:v for k,v in t.items() if k!='dev'} for g,t in tables.items()},'M2':{'pairs':pairs,'H2_separation_pairs':sig,'H2_holds':bool(sig),'converse_pairs':conv},'baseline_checks':match,'scientific_pass':None}
