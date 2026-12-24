#!/usr/bin/env python3
"""Program A. usage: certA.py rates.json
Exact check of a uniform network: approximate eigenbasis + exact residual + Gershgorin discs.
Floats only PROPOSE the eigenbasis; every inequality is decided on integers/Fractions."""
import json,sys
from fractions import Fraction as F
import mpmath as mp
d=json.load(open(sys.argv[1])); n=d['n']; K=[[F(0)]*n for _ in range(n)]
for i,j,v in d['rates']:
    assert i!=j and K[i][j]==0; K[i][j]=F(v); assert K[i][j]>0
for i in range(n):
    for j in range(n): assert (K[i][j]>0)==(K[j][i]>0),'one-way link'
seen={0};st=[0]
while st:
    a=st.pop()
    for b in range(n):
        if K[a][b]>0 and b not in seen: seen.add(b);st.append(b)
assert len(seen)==n,'not connected'
for i in range(n): assert sum(K[i])==sum(K[j][i] for j in range(n)),'not uniform'
Q=[[K[i][j] if i!=j else -sum(K[i]) for j in range(n)] for i in range(n)]
# rational upper bound of ln(r), r>=1 : 2*atanh(z), z=(r-1)/(r+1), geometric tail, rounded up
def lnup(r):
    z=(r-1)/(r+1); z=F(-((-z.numerator*10**40)//z.denominator),10**40); s=F(0); t=z; N=200; S=10**60
    tot=0; T=t; z2=z*z
    acc=F(0)
    for k in range(N):
        acc+=T/(2*k+1); T=T*z2; T=F(-((-T.numerator*S)//T.denominator),S)
    acc+=T/((2*N+1)*(1-z2)); return 2*acc
sig=F(0)
for i in range(n):
    for j in range(i+1,n):
        a,b=max(K[i][j],K[j][i]),min(K[i][j],K[j][i])
        if a>b: sig+=(a-b)*lnup(a/b)
sig/=n
mp.mp.dps=60; P=10**45
E,V=mp.eig(mp.matrix([[mp.mpf(x.numerator)/x.denominator for x in r] for r in Q]))
W=V**-1
fx=lambda z:(int(mp.nint(mp.re(z)*P)),int(mp.nint(mp.im(z)*P)))
Vi=[[fx(V[i,j]) for j in range(n)] for i in range(n)];Wi=[[fx(W[i,j]) for j in range(n)] for i in range(n)];D=[fx(E[i]) for i in range(n)]
den=1
from math import lcm
for r in Q:
    for x in r: den=lcm(den,x.denominator)
Qi=[[int(x*den) for x in r] for r in Q]
mul=lambda a,b:(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
# R = P*den*(QV - VD) exact integers over P^2*den
R=[[None]*n for _ in range(n)]
for i in range(n):
    for j in range(n):
        re=sum(Qi[i][k]*Vi[k][j][0] for k in range(n))*P; im=sum(Qi[i][k]*Vi[k][j][1] for k in range(n))*P
        u=mul(Vi[i][j],D[j]); R[i][j]=(re-den*u[0],im-den*u[1])
def prod(A,B):
    C=[[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            a=b=0
            for k in range(n):
                u=mul(A[i][k],B[k][j]);a+=u[0];b+=u[1]
            C[i][j]=(a,b)
    return C
WV=prod(Wi,Vi); eps=max(sum(abs(WV[i][j][0]-(P*P if i==j else 0))+abs(WV[i][j][1]) for j in range(n)) for i in range(n)); eps=F(eps,P*P)
WR=prod(Wi,R); nr=max(sum(abs(a)+abs(b) for a,b in row) for row in WR); nr=F(nr,P**3*den)
assert eps<1; rad=nr/(1-eps)       # ||V^-1 R||_inf <= rad, every Gershgorin disc has radius <= rad
print('disc radius <= %.3e'%float(rad))
c=[(F(a,P),F(b,P)) for a,b in D]
order=sorted(range(n),key=lambda i:-c[i][0])
z=order[0]; assert abs(c[z][0])<=rad and abs(c[z][1])<=rad
pair=[i for i in order[1:3]]; pair.sort(key=lambda i:-c[i][1]); p,q=pair
for i in (z,p,q):
    for j in range(n):
        if j!=i: assert max(abs(c[i][0]-c[j][0]),abs(c[i][1]-c[j][1]))>2*rad,'discs not isolated'
assert c[q][1]+rad<0<c[p][1]-rad
ghi,glo=-c[p][0]+rad,-c[p][0]-rad; wlo=c[p][1]-rad
for i in range(n):
    if i not in (z,p,q): assert -c[i][0]-rad>ghi,'another mode as slow'
assert glo>0 and wlo>ghi
up=sig*ghi/wlo**2
print('n =',n,' gamma ~',float(ghi),' omega ~',float(wlo),' sigma <=',float(sig),' next decay ~',float(-c[order[3]][0]))
assert up<1; print('CERTIFIED  R <= %.12f < 1'%(float(up)+1e-12))
