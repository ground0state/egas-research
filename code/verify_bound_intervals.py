"""Rational interval certificates for entropy bounds (no floating-point tests)."""
from fractions import Fraction as Q
from math import isqrt

def I(x):
    return (Q(x),Q(x)) if not isinstance(x,tuple) else x

def add(x,y):
    x,y=I(x),I(y);return (x[0]+y[0],x[1]+y[1])
def neg(x):
    x=I(x);return (-x[1],-x[0])
def sub(x,y):return add(x,neg(y))
def mul(x,y):
    x,y=I(x),I(y);s=[a*b for a in x for b in y];return (min(s),max(s))
def div(x,y):
    y=I(y);assert y[0]>0;return mul(x,(1/y[1],1/y[0]))
def ln(x,N=100):
    x=Q(x);assert x>0;z=(x-1)/(x+1)
    s=2*sum((z**(2*k+1)/Q(2*k+1) for k in range(N)),Q(0))
    e=2*abs(z)**(2*N+1)/(Q(2*N+1)*(1-z*z))
    return (s-e,s+e)
def lg(x):return div(ln(x),ln(2))
def h(p):
    p=Q(p);return neg(add(mul(p,lg(p)),mul(1-p,lg(1-p))))
D=10**30;s=isqrt(2*D*D);d=(Q(s,D),Q(s+1,D));w=add(1,mul(Q(1,2),d));b=sub(w,d)
def g3(p):return add(mul(d,h((1-p)/2)),mul(b,h(p)))
def g4(p):return add(mul(w,h((1-p)/3)),mul(sub(2,w),h(p)))
def g3prime(p):return sub(mul(b,lg((1-p)/p)),mul(mul(Q(1,2),d),lg((1+p)/(1-p))))
def g4prime(p):
    return sub(mul(sub(2,w),lg((1-p)/p)),mul(mul(Q(1,3),w),lg((2+p)/(1-p))))
def cond(p):
    a=(1-p)/3;j=neg(add(mul(3*a,lg(a)),mul(p,lg(p))))
    return sub(mul(Q(1,2),sub(j,h(a))),2*a)
def pp(x):return tuple(float(y) for y in x)
old3=mul(w,h(Q(1,3)));old4=mul(2,h(Q(1,4)))
assert g3(Q(1,4))[0]>old3[1]
assert 13**13>2**20*5**10*3**3 and cond(Q(1,6))[0]>0
assert g4(Q(1,6))[0]>old4[1]
# Strictly enclose the maximizing p for W3, and admissibility threshold for W4.
l3,r3=Q('0.23725205255'),Q('0.23725205257')
l4,r4=Q('0.16379354179'),Q('0.16379354182')
assert g3prime(l3)[0]>0 and g3prime(r3)[1]<0
assert cond(l4)[1]<0 and cond(r4)[0]>0
# Independently certify the analytic endpoint argument and the derivative sign.
p_test=Q(4,25)
assert 3**18 < 2**9*7**7 and cond(p_test)[1]<0 and p_test<l4
assert Q(17,10)<w[0] and Q(21,4)**2<2**5 and Q(18,7)**3>2**4
assert g4prime(p_test)[1]<-Q(1,180)
# g4''<0 by strict entropy concavity; bracket g4'(p0) using endpoint derivatives.
D4=(g4prime(r4)[0],g4prime(l4)[1])
assert Q('-0.092')<D4[0]<=D4[1]<Q('-0.091')
# h is increasing up to 1/2, so bound each h at its interval endpoints.
G=add(mul(d,(h((1-r3)/2)[0],h((1-l3)/2)[1])),mul(b,(h(l3)[0],h(r3)[1])))
B=add(mul(w,(h((1-r4)/3)[0],h((1-l4)/3)[1])),mul(sub(2,w),(h(l4)[0],h(r4)[1])))
assert old3[1]<G[0]<G[1]<B[0]<B[1]<w[0] and old4[1]<B[0]
print('W3 old bound',pp(old3),'rational p=1/4',pp(g3(Q(1,4))))
print('W4 old bound',pp(old4),'rational p=1/6',pp(g4(Q(1,6))))
print('certified gamma_* interval',pp(G),'beta_* interval',pp(B))
print('certified g4 derivative at p0',pp(D4),'(negative throughout admissible interval by strict concavity)')
print('All inequalities proved by exact rational interval arithmetic.')
