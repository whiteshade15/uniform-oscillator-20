#!/usr/bin/env python3
"""Program B. usage: certB.py rates.json   (standard library only, no floating point in decisions)
Exact characteristic polynomial, Routh count of slow roots, and a root-distance bound."""
import json,sys
from fractions import Fraction as Fr
data=json.load(open(sys.argv[1])); N=data['n']; rate={(a,b):Fr(v) for a,b,v in data['rates']}
if len(rate)!=len(data['rates']) or any(a==b or v<=0 for (a,b),v in rate.items()): sys.exit('bad rates')
if any((b,a) not in rate for a,b in rate): sys.exit('one-way link')
comp=list(range(N))
def root(a):
    while comp[a]!=a: a=comp[a]
    return a
for a,b in rate: comp[root(a)]=root(b)
if len({root(a) for a in range(N)})!=1: sys.exit('disconnected')
net=[Fr(0)]*N; scale=1
for (a,b),v in rate.items():
    net[a]-=v; net[b]+=v; scale=scale*v.denominator//__import__('math').gcd(scale,v.denominator)
if any(net): sys.exit('not uniform')
M=[[0]*N for _ in range(N)]                       # integer matrix scale*Q
for (a,b),v in rate.items(): M[a][b]+=int(v*scale); M[a][a]-=int(v*scale)
# Faddeev-LeVerrier: x^N + c1 x^(N-1)+...
coef=[1]; B=[[int(i==j) for j in range(N)] for i in range(N)]
for k in range(1,N+1):
    MB=[[sum(M[i][l]*B[l][j] for l in range(N) if M[i][l]) for j in range(N)] for i in range(N)]
    t=sum(MB[i][i] for i in range(N)); assert t%k==0; ck=-t//k; coef.append(ck)
    B=[[MB[i][j]+(ck if i==j else 0) for j in range(N)] for i in range(N)]
assert coef[-1]==0; q=coef[:-1]; deg=N-1           # q = char poly / x, high degree first, roots of scale*Q
assert q[-1]!=0
def shift(p,s):                                    # p(t+s)
    p=[Fr(c) for c in p]; out=[]
    while p:
        for i in range(1,len(p)): p[i]+=p[i-1]*s
        out.append(p.pop())
    return out[::-1]
def right_half(p):                                 # number of roots with Re>0 (regular Routh table)
    r0=p[0::2]; r1=p[1::2]; col=[r0[0]]
    for _ in range(len(p)-1):
        r1=r1+[Fr(0)]*(len(r0)-len(r1)); 
        if r1[0]==0: sys.exit('singular Routh table')
        col.append(r1[0]); f=r0[0]/r1[0]
        nxt=[r0[i+1]-f*r1[i+1] for i in range(len(r0)-1)]
        while len(nxt)>1 and nxt[-1]==0: nxt.pop()
        r0,r1=r1,nxt or [Fr(0)]
    return sum((col[i]>0)!=(col[i+1]>0) for i in range(len(col)-1))
# Newton in rational complex arithmetic from the hint, rounded to a 1e-40 grid
G=10**40; rd=lambda x:Fr(round(x*G),G)
def ev(z):
    a=(Fr(0),Fr(0)); b=(Fr(0),Fr(0))
    for c in q:
        b=(b[0]*z[0]-b[1]*z[1]+a[0], b[0]*z[1]+b[1]*z[0]+a[1])
        a=(a[0]*z[0]-a[1]*z[1]+c, a[0]*z[1]+a[1]*z[0])
    return a,b
z=tuple(Fr(h)*scale for h in data['hint'])
for _ in range(12):
    a,b=ev(z); m=b[0]**2+b[1]**2; z=(rd(z[0]-(a[0]*b[0]+a[1]*b[1])/m), rd(z[1]-(a[1]*b[0]-a[0]*b[1])/m))
a,b=ev(z); r2=deg*deg*(a[0]**2+a[1]**2)/(b[0]**2+b[1]**2)   # some root lies within deg*|q/q'|
r=Fr(1,10**25); assert r2<=r*r
g_hi=-z[0]+r; g_lo=-z[0]-r; w_lo=z[1]-r
assert g_lo>0 and w_lo>g_hi
cut=g_hi*(1+Fr(1,10**6))
cnt_wide=right_half(shift(q,-cut)); cnt_zero=right_half([Fr(c) for c in q])
print('roots with decay below gamma*(1+1e-6):',cnt_wide,'; growing roots:',cnt_zero)
assert cnt_wide==2 and cnt_zero==0                # exactly the simple pair and its conjugate
# sigma: ln(u) <= sum over factors via ln(1+e) with u=(m+e): use exp lower bound by bisection
def exp_low(x):
    s=t=Fr(1)
    for k in range(1,60): t=rd(t*x/k-Fr(1,G)) if t>0 else Fr(0); s+=max(t,Fr(0))
    return s
def log_up(u):
    lo,hi=Fr(0),Fr(1)
    while exp_low(hi)<u: hi*=2
    for _ in range(60):
        mid=(lo+hi)/2
        if exp_low(mid)>=u: hi=mid
        else: lo=mid
    return hi                                      # exp(hi) >= u
s=Fr(0)
for (a,b),v in rate.items():
    w=rate[b,a]
    if v>w: s+=(v-w)*log_up(v/w)
s/=N
R=s*(g_hi/scale)/(w_lo/scale)**2
print('N',N,'gamma %.12f omega %.12f sigma %.12f'%(g_hi/scale,w_lo/scale,s)); assert R<1
print('CERTIFIED  R <= %.12f < 1'%(float(R)+1e-12))
