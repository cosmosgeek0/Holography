"""Exact rational replay of formulas for the already recorded E9 and E14
inputs and E5/E7 cost orderings. New arithmetic check for this paper, not
recovered original program bytes. No network search or external access.
Contacts: admin@cosmosgeek.org; b321014@iiit-bh.ac.in
OpenAI ChatGPT assisted with proof reconstruction and checking.
"""
from fractions import Fraction as F
from math import prod
if not __debug__:
    raise SystemExit('Use assertions enabled.')

def abc(X,Y,Z):
    D=lambda w: 3+w-Y+w*Y
    side=lambda w: 4*w*(3+Y)/((3+w)*D(w))
    return side(X),side(Z),4*Y*(3-X)*(3-Z)/(3*D(X)*D(Z))

def paired_factor(moduli):
    X,Y,Z=moduli; a,b,c=abc(*moduli)
    D=lambda w: 3+w-Y+w*Y
    return 192*c/((3+X)*(3+Z)*D(X)*D(Z)*(1-a)*(1-b))

def projective_order(moduli):
    # Slope is sqrt(3) times h. Evaluate factors right-to-left.
    slopes=[]; signs=[]
    for j,h in [(1,F(1)),(0,F(1,3)),(0,F(-1,3)),(2,F(-1)),(3,F(-1)),(3,F(1))]:
        sign=1
        for k in reversed(range(j)):
            h/=moduli[k]
            if k:
                sigma=1 if k==1 else -1
                den=3*(1-sigma*h)
                assert den != 0
                if den<0: sign=-sign
                h=(3*h+sigma)/den
        slopes.append(-h); signs.append(sign)
    assert signs==[1,1,1,1,1,-1]
    assert all(x<y for x,y in zip(slopes,slopes[1:]))
    assert moduli[1]<1
    return slopes

left=(F(1,10),F(1,5),F(1,100));right=(F(1,100),F(2,5),F(1,10))
for row in (left,right): projective_order(row)
ratio=paired_factor(left)*paired_factor(right)
assert ratio==F(128000000000000000000,68247312965034424281)>1
print('Paired frame: exact exp[2(K-T)] =',ratio)

neg=[(F(149,100),F(3,5),F(149,100)),(F(1,10**6),F(17,10),F(1,10**6))]
cs=[]; lower=[]
for row,hi in zip(neg,(F(26,25),F(181,50))):
    a,b,c=abc(*row);cs.append(c)
    assert a==b and hi**2>1+c
    lower.append((1-a)*(1+c-a)/(a*(1+hi)**2))
assert prod(cs)==F(87213766857459690425,90652990557403039974)<1
assert prod(lower)>F(27,10)
assert neg[0][1]*neg[1][1]==F(51,50)
print('E9: exact c product <1, both H products >27/10, middle modulus product 51/50.')

for sigma,upper in ((1,F(908,1000)),(-1,F(905,1000))):
    h=F(1,100);eta=F(1,2)
    x=[F(-5),F(-3),-3+h+sigma*eta*h,F(1),F(3),3+h-sigma*eta*h]
    d=lambda i,j:x[j-1]-x[i-1]
    a=d(2,3)*d(1,4)/(d(1,3)*d(2,4)); b=d(1,4)*d(5,6)/(d(1,5)*d(4,6)); c=d(1,2)*d(4,5)/(d(2,4)*d(1,5))
    hi=F(1061,1000); assert c==F(1,8) and hi**2>1+c
    assert F(27,16)*c*(1+hi)**2/((1-a)*(1-b))<upper
print('Final deformed input: tau_L<0.908 and tau_R<0.905, so R<T.')

delta=F(1,100);U=lambda s:2*s*(1+5*s);V=lambda s:2-s*s/2
assert 4*delta*(1+5*delta**2)*(1+5*delta)<(1-delta)**2
assert 20*U(delta)<V(delta)
assert U(delta)<V(delta) and U(delta**2)<V(delta**2)
print('E14: strict exact divider comparisons passed (D=10+sqrt(99)<20).')
