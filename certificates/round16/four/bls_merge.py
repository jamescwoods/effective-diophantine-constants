"""Combine auxiliary pools and active physical maxima, preserving rational replay input."""
from bls_opt import *
from bls_cols import price
from scipy.optimize import minimize_scalar
import pickle
from glob import glob
def main():
 tag=sys.argv[1];ps=[tuple(q[0]) for q in json.load(open(sys.argv[2]))['items']]
 if len(sys.argv)>3:
  for arg in sys.argv[3:]:
   for p,w in json.load(open(arg))['items']:
    p=tuple(p)
    if p not in ps and tuple(-x for x in p) not in ps:ps.append(p)
 pool=set()
 for ff in glob('/tmp/r16ll*.pkl'):
  pool.update(pickle.load(open(ff,'rb')))
 pp0=Path('/tmp/r16_bls_pool.pkl')
 if pp0.exists():pool.update(tuple(p) for p in pickle.load(open(pp0,'rb')))
 pool=sorted(pool);print('pool',len(pool),flush=True)
 for it in range(10):
  mu,w,R,piv,ww,ls,dc=solve(ps)
  data=dict(base=3315,ends=[1755,1768,1785],scale=10**11,R=R,items=[[list(p),int(ceil(x*1e11))]for p,x in zip(ps,w)if x>1e-11]);Path(__file__).with_name(tag+'.json').write_text(json.dumps(data))
  pp=price(pool,piv,ww,ls,dc,mu,R);new=[(m,p) for m,p in pp if p not in ps and tuple(-x for x in p) not in ps][:20];print('priced',new[:2],flush=True)
  if not new:break
  ps += [p for m,p in new]
if __name__=='__main__':main()
