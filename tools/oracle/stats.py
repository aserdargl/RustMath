"""Compare `--to test` and `--to random` with SciPy: python stats.py <rustmath-cli.exe>"""
import subprocess,random,sys,numpy as np
from scipy import stats
from concurrent.futures import ThreadPoolExecutor
R=sys.argv[1]; rnd=random.Random(3)
def cli(t,q):
    r=subprocess.run([R,'--to',t,q],capture_output=True,timeout=30); return r.stdout.decode('utf8'),r.stderr.decode('utf8')
def data(n,m=0): return [round(rnd.gauss(m,1.5),2) for _ in range(n)]
J=[]
s=lambda x:','.join(map(str,x))
for _ in range(20):
    a,b=data(rnd.randint(5,15),1),data(rnd.randint(4,15)); c=data(len(a)); g=data(6,.5)
    J+=[('t; %s; mu=0.4'%s(a),stats.ttest_1samp(a,.4)),('t; %s; %s'%(s(a),s(b)),stats.ttest_ind(a,b,equal_var=False)),
        ('eşli; %s; %s'%(s(a),s(c)),stats.ttest_rel(a,c)),('anova; %s; %s; %s'%(s(a),s(b),s(g)),stats.f_oneway(a,b,g))]
    o=[rnd.randint(5,40) for _ in range(5)]; e=[sum(o)/5]*5
    J.append(('uyum; %s; %s'%(s(o),s(e)),stats.chisquare(o,e)))
    t=np.array([[rnd.randint(4,30) for _ in range(3)] for _ in range(2)])
    x=stats.chi2_contingency(t,correction=False); J.append(('bağımsızlık; '+'; '.join(s(r) for r in t.tolist()),(x[0],x[1])))
    J.append(('ks; %s; mu=0; sigma=1.5'%s(a),stats.kstest(a,stats.norm(0,1.5).cdf)))
def one(j):
    o,e=cli('test',j[0])
    try:
        ls=o.splitlines(); st=float(ls[1].split('=')[1].split(',')[0]); p=float([l for l in ls if l.startswith('p =')][0][3:])
    except Exception: return 'OKUNMADI',j[0],o+e
    ok=abs(st-j[1][0])<1e-6*(1+abs(st)) and abs(p-j[1][1])<1e-7
    return ('ok' if ok else 'YANLIS'),j[0],(st,p,tuple(j[1])[:2])
D=[('Normal(1,2)',stats.norm(1,2)),('Exponential(3)',stats.expon(scale=1/3)),('Gamma(2.5,1.5)',stats.gamma(2.5,scale=1.5)),('Beta(2,3)',stats.beta(2,3)),('Uniform(-1,4)',stats.uniform(-1,5)),('Student(7)',stats.t(7)),('ChiSquare(4)',stats.chi2(4)),('Cauchy(1,2)',stats.cauchy(1,2)),('Weibull(2,3)',stats.weibull_min(2,scale=3)),('LogNormal(0,0.5)',stats.lognorm(.5)),('Poisson(4)',stats.poisson(4)),('Binomial(9,0.3)',stats.binom(9,.3)),('Geometric(0.2)',stats.geom(.2))]
K=[]
for n,d in D:
    for x in (1,3): K.append((f'X~{n}; P(X<={x})',d.cdf(x)))
    if 'Cauchy' not in n:
        K+= [(f'X~{n}; E(X)',d.mean()),(f'X~{n}; Var(X)',d.var()),(f'X~{n}; E(X^3)',d.moment(3))]
def two(k):
    o,e=cli('random',k[0]); t=o.strip().splitlines()[-1] if o.strip() else ''
    try: v=float(t.split('\\approx')[-1] if '\\approx' in t else t.split('= ')[-1])
    except Exception:
        import re
        m=re.fullmatch(r'(-?)\\frac\{(\d+)\}\{(\d+)\}',t.split('= ')[-1]) if t else None
        if not m: return 'OKUNMADI',k[0],(o+e)[:160],k[1]
        v=int(m[2])/int(m[3])*(-1 if m[1] else 1)
    return ('ok' if abs(v-k[1])<1e-7*(1+abs(k[1])) else 'YANLIS'),k[0],v,k[1]
with ThreadPoolExecutor(4) as ex: r=list(ex.map(one,J))+list(ex.map(two,K))
print({k:sum(x[0]==k for x in r) for k in ('ok','YANLIS','OKUNMADI')})
for x in [x for x in r if x[0]!='ok'][:14]: print(x)
sys.exit(any(x[0]!='ok' for x in r))
