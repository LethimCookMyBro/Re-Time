from pathlib import Path
import json,os,sys,subprocess

p=Path(__file__).resolve()
repo=p.parents[2]
source=repo/'chronos/chronos_next_drive/throat_source.py'


def main():
    runs=[]
    for case,eta,ell,q,n,order in [
        ('shot',None,13,16,2048,12),
        ('shot',None,26,32,8192,16),
        ('shot',None,40,48,16384,16),
        ('shot',None,56,64,16384,20),
        ('shot',1/8192,36,48,8192,16),
        ('shot',1/131072,36,48,8192,16),
        ('shot',1/262144,36,48,8192,16),
        ('shot',2**-20,32,48,8192,16),
        ('shot',2**-22,32,48,8192,16),
        ('shot',2**-26,32,48,8192,16),
        ('shot',2**-30,26,32,4096,14),
        ('shot',2**-30,40,48,16384,18),
        ('bridge',None,26,32,2048,14),
        ('bridge',None,48,64,8192,18),
        ('optical-ern',None,48,64,8192,18)]:
        args=['--case',case,'--count',str(ell),'--qmax',str(q),'--cells',str(n),'--order',str(order)]
        if eta:args+=['--eta',str(eta)]
        z=subprocess.run([sys.executable,'-B',str(source),*args],cwd=repo,capture_output=True,
                         env=dict(os.environ,OPENBLAS_NUM_THREADS='1'),check=True)
        row=json.loads(z.stdout); row['command_arguments']=args
        runs.append(row)
        m=row['estimate']
        print(case,eta,ell,q,n,order,*[round(m[k],14) for k in ('pr','radial_null','angular_null')],flush=True)
    fields=('rho','pr','pt','radial_null','angular_null')
    p4=runs[-2]
    def diff(a,b):return max(abs(a['estimate'][k]-b['estimate'][k]) for k in fields)
    ref=json.loads((p.parent.parent/'dressed-rn-reference-verification'/'results.json').read_bytes())
    v=next(v for v in ref['complete_conformal_bridges'] if v['p']==4)
    scale=v['throat_radius']**4
    t,r,a=v['stress_mixed_t_r_angular_at_throat']
    raw=dict(zip(fields,[scale*x for x in (-t,r,a,r-t,a-t)]))
    error={k:p4['estimate'][k]-raw[k] for k in fields}
    assert diff(runs[2],runs[3])<3e-11 and diff(runs[-3],runs[-2])<1e-8
    assert max(map(abs,error.values()))<6e-6
    for row in runs[:7]:
        x=row['computed_source_8piGa2'];y=row['geometry_required_8piGa2']
        assert x['radial_null']>0>y['radial_null'] and abs(x['pr']/y['pr']-1)<.002
    for row in runs[7:-3]:
        assert abs(row['relative_null_mismatch']-1)<.001
    assert diff(runs[-4],runs[-5])<1e-11
    assert abs(runs[3]['computed_source_8piGa2']['pr']/runs[3]['geometry_required_8piGa2']['pr']-1)<.0005
    data=dict(runs=runs,bridge_independent_conformal_check=raw,bridge_direct_minus_conformal=error,
              bridge_single_component_half_stroke_in_a4_over_hbar=v['throat_radial_stroke_scale']*scale,
              status="Numerical exclusions of the sampled static scalar shoots in the fixed scheme. No interval enclosure of the infinite mode sum or physical traversal test.")
    (p.parent/'results.json').write_bytes((json.dumps(data,indent=2,allow_nan=False)+'\n').encode())
    print('independent bridge check:',error,flush=True)

if __name__=='__main__': main()
