"""Full exact finite grid by default. --quick checks small B plus independent sample integrals."""
import sys,subprocess,tempfile,shutil
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import ceil
root=Path(__file__).resolve().parent
def mass(a,B,S):
    cuts={F(x) for x in range(1,S+1)}
    for e in a:
        cuts|={F(k*B,e) for k in range(1,e*S//B+1) if B*k>=e}
    cut=sorted(cuts);t=F(sum(a),B)-1;c=F(1,S)
    for l,r in zip(cut,cut[1:]):
        s=(l+r)/2;n=sum(e*s//B for e in a)-int(s);end=min(r,n/t)
        if end>l:c+=1/l-1/end
    assert c>=F(1,S)
    return c
def main():
    quick='--quick' in sys.argv
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        shutil.copy(root/'enclose.py',d)
        subprocess.run([sys.executable,d/'enclose.py'],check=True)
        for t in (21,54,56,64):assert (root/f'logs{t}.txt').read_bytes()==(d/f'logs{t}.txt').read_bytes()
        exe=d/'scan'
        subprocess.run(['g++','-O3','-std=c++17',root/'exact.cpp','-o',exe],check=True)
        for t in (21,54,56,64):
            out=subprocess.check_output([exe,str(t),'9' if quick else '60','0','25000'],cwd=d,text=True)
            print(out.strip())
            assert 'lacks sign proof 0 potentially <=116 0' in out
            if not quick:assert out.rstrip()==(root/f'buffer{t}.txt').read_text().rstrip()
        # Continuous weight bounds, analytic high-weight part.
        from enclose import ln
        cc=d/'boxes'
        subprocess.run(['g++','-O3','-std=c++17',root/'continuum.cpp','-o',cc],check=True)
        for label,left,right,margin in [(21,21,28,150000),(54,54,72,120000),(56,56,84,400000),(64,54,64,4000000)]:
            assert 10*ln(F(right-left,4))[0]-ln(F(right))[1]-10**7>margin
            out=subprocess.check_output([cc,str(label),str(margin)],cwd=d,text=True)
            assert out.rstrip()==(root/f'continuum{label}.txt').read_text().rstrip()
            print(out.strip())
        audit=d/'test.cpp'
        audit.write_text('#define main hide_main\n#include "'+str(root/'exact.cpp')+'"\n#undef main\nint main(){int B,s;A w;while(std::cin>>B>>s>>w[0]>>w[1]>>w[2]>>w[3])std::cout<<m_upper(w,B,s)<<"\\n";}\n')
        small=d/'local';subprocess.run(['g++','-std=c++17','-O2',audit,'-o',small],check=True)
        examples=[(5,w,S) for w in product((1,3,5),repeat=4) if 5<sum(w)<=15 for S in (6,24)]
        req=''.join(' '.join(map(str,(b,S,*w)))+'\n' for b,w,S in examples)
        data=subprocess.check_output([small],text=True,input=req).split()
        for (b,w,S),v in zip(examples,data,strict=True):
            m=mass(w,b,S)
            assert ceil(10**7*m)<=int(v)<=ceil(10**7*m)+6*S
        print('independent analytic mass checks',len(examples))
        aud=d/'rect.cpp'
        aud.write_text('#define main boxmain\n#include "'+str(root/'continuum.cpp')+'"\n#undef main\nint main(){int a,S;A h;while(std::cin>>a>>S>>h[0]>>h[1]>>h[2]>>h[3])std::cout<<upper(h,a,S)<<"\\n";}\n')
        rexe=d/'rect';subprocess.run(['g++','-std=c++17','-O2',aud,'-o',rexe],check=True)
        base=2**18;rect=[]
        for ds in product([0,1,3,5],repeat=4):
            hi=[t*base//2 for t in ds]
            for drop in (0,1,3):
                al=sum(hi)-drop*base//8
                if al<=base:continue
                rect.append((hi,al))
        req=''.join(' '.join(map(str,(al,6,*hi)))+'\n' for hi,al in rect)
        data=subprocess.check_output([rexe],text=True,input=req).split()
        for (hi,al),row in zip(rect,data,strict=True):
            S=6;start=F(base,max(hi));ts={start,F(S)}
            ts.update(F(k) for k in range(S+1) if start<=k<=S)
            for h in hi:
                if h:ts.update(F(k*base,h) for k in range(1,h*S//base+1) if k*base>=h*start)
            cuts=sorted(ts);v=F(1,S)
            for l,r in zip(cuts,cuts[1:]):
                mid=(r+l)/2;f=sum(h*mid//base for h in hi)-int(mid)
                end=min(r,F(f,F(al,base)-1))
                if end>l:v+=1/l-1/end
            assert ceil(10**7*v)<=int(row)<=ceil(10**7*v)+len(cuts)
        print('independent rectangular deletion-mass tests:',len(rect))

if __name__=='__main__':main()
