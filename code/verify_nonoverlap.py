"""Exact eleven-vertex planar zero with disjoint nonincident edges.

Computes the coefficient identity in Q(sqrt(3),sqrt(19)), then certifies
the unique algebraic zero in a rational interval. Rational interval
arithmetic certifies all vertex separations and all 45 pairs of segments.
No floating-point evaluation or nonstandard dependency is used.
"""
from itertools import permutations
from fractions import Fraction as Q
import json
import sys

# a+b sqrt(3)+c sqrt(19)+d sqrt(57)
ZERO=(0,0,0,0)
ONE=(1,0,0,0)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def neg(x):return tuple(-a for a in x)
def sub(x,y):return add(x,neg(y))
def scale(k,x):return tuple(k*a for a in x)
def mul(x,y):
    out=[0]*4
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            common=i&j
            factor=(3 if common&1 else 1)*(19 if common&2 else 1)
            out[i^j]+=a*b*factor
    return tuple(out)
def J(v):return (neg(v[1]),v[0])
def wedge(v,w):return sub(mul(v[0],w[1]),mul(v[1],w[0]))
def vmul(M,v):return tuple(add(mul(row[0],v[0]),mul(row[1],v[1])) for row in M)
def norm(v):return add(mul(v[0],v[0]),mul(v[1],v[1]))
def permanent(M):
    out=ZERO
    for p in permutations(range(len(M))):
        term=ONE
        for i in range(len(M)):term=mul(term,M[i][p[i]])
        out=add(out,term)
    return out

rt3=(0,1,0,0);rt19=(0,0,1,0);rt57=(0,0,0,1)
two=scale(2,ONE)
Z=[(two,ZERO),(ONE,rt3),(neg(ONE),rt3)]
T=[[(two,ZERO),(ZERO,two)],[(ONE,neg(rt3)),(rt3,ONE)],[(neg(ONE),neg(rt3)),(rt3,neg(ONE))]]
u0=(sub(rt57,ONE),add(rt19,rt3))
v0=(add(rt57,ONE),sub(rt19,rt3))
U=[vmul(t,u0) for t in T];V=[vmul(t,v0) for t in T]
if not all(norm(z)==scale(4,ONE) for z in Z):raise ValueError('Wrong root spinor norm')
if not all(norm(z)==scale(320,ONE) for z in U+V):raise ValueError('Wrong leaf spinor norm')

def hub_matrix(replace=False):
    msgs=[]
    for j in range(3):
        leaf=[J(U[j]),V[j] if replace and j==0 else J(V[j])]
        parts=[J(Z[j]),U[j],V[j]]
        m=(ZERO,ZERO)
        for p in permutations(range(3)):
            scalar=mul(wedge(parts[p[1]],leaf[0]),wedge(parts[p[2]],leaf[1]))
            m=tuple(add(m[k],mul(parts[p[0]][k],scalar)) for k in range(2))
        msgs.append(m)
    return [[wedge(z,m) for m in msgs] for z in Z]

DEN=409600**3
F0=tuple(Q(x,DEN) for x in permanent(hub_matrix(False)))
F1=tuple(Q(x,DEN) for x in permanent(hub_matrix(True)))
if F0!=(Q(13821,31250),0,0,0):raise ValueError('Wrong exact F0 coefficient: '+str(F0))
if F1!=(0,Q(729513,100000),Q(66381,500000),0):raise ValueError('Wrong exact F1 coefficient: '+str(F1))

class Interval:
    def __init__(self,lo,hi=None):
        self.lo=Q(lo);self.hi=Q(lo if hi is None else hi)
        if self.lo>self.hi:raise ValueError('Reversed interval')
    def __add__(self,other):
        if not isinstance(other,Interval):other=Interval(other)
        return Interval(self.lo+other.lo,self.hi+other.hi)
    __radd__=__add__
    def __neg__(self):return Interval(-self.hi,-self.lo)
    def __sub__(self,other):return self+-other if isinstance(other,Interval) else self+(-Q(other))
    def __rsub__(self,other):return -self+other
    def __mul__(self,other):
        if not isinstance(other,Interval):other=Interval(other)
        v=[self.lo*other.lo,self.lo*other.hi,self.hi*other.lo,self.hi*other.hi]
        return Interval(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,other):
        if not isinstance(other,Interval):other=Interval(other)
        if other.lo<=0<=other.hi:raise ZeroDivisionError('Interval denominator contains zero')
        return self*Interval(1/other.hi,1/other.lo)
    def __repr__(self):return '['+str(self.lo)+','+str(self.hi)+']'
    def sign(self):return 1 if self.lo>0 else -1 if self.hi<0 else 0

def geometry_certificate():
    r3=Interval(Q(173205,100000),Q(173206,100000))
    r19=Interval(Q(435889,100000),Q(435890,100000))
    if not (r3.lo*r3.lo<3<r3.hi*r3.hi and r19.lo*r19.lo<19<r19.hi*r19.hi):
        raise ValueError('Invalid square-root bounds')
    def embed(x):return x[0]+x[1]*r3+x[2]*r19+x[3]*(r3*r19)
    f0=Interval(F0[0]);f1=embed(F1)
    eta=Interval(Q(-17,500),Q(-33,1000))
    def polynomial(t):return 2*f0*t*t+f1*t+f0
    if not (polynomial(eta.lo).sign()==-1 and polynomial(eta.hi).sign()==1):
        raise ValueError('Root not bracketed')
    if not (4*f0*eta+f1).sign()==1:raise ValueError('Root not unique in bracket')
    def n(v,norm):
        a,b=v
        return (embed(scale(2,mul(a,b)))/norm,embed(sub(mul(a,a),mul(b,b)))/norm)
    P=[(Interval(0),Interval(0))];edges=[]
    for j in range(3):
        base=n(Z[j],4);mid=len(P);P.append(base);edges.append((0,mid))
        ua=n(U[j],320);leaf=len(P);P.append(tuple(base[k]+ua[k] for k in range(2)));edges.append((mid,leaf))
        vb=n(V[j],320);leaf=len(P);P.append(tuple(base[k]+2*vb[k] for k in range(2)));edges.append((mid,leaf))
        if j==0:
            cosine=(1-eta*eta)/(1+eta*eta);sine=2*eta/(1+eta*eta)
            wd=(cosine*vb[0]+sine*vb[1],cosine*vb[1]-sine*vb[0])
            last=len(P);P.append(tuple(P[leaf][k]+wd[k] for k in range(2)));edges.append((leaf,last))
    def orient(a,b,c):
        return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    def separated(a,b):return a.hi<b.lo or b.hi<a.lo
    for i,a in enumerate(P):
        for j,b in enumerate(P[i+1:],i+1):
            if not any(separated(a[k],b[k]) for k in range(2)):
                raise ValueError('Distinct vertices not certified: '+str((i,j)))
    proofs=[]
    for ei,(a,b) in enumerate(edges):
        for ej,(c,d) in enumerate(edges[ei+1:],ei+1):
            shared=set((a,b))&set((c,d))
            if shared:
                hub=next(iter(shared));first=next(v for v in (a,b) if v!=hub);second=next(v for v in (c,d) if v!=hub)
                det=orient(P[hub],P[first],P[second])
                if det.sign()==0:raise ValueError('Incident nonoverlap not certified: '+str((ei,ej)))
                proofs.append((ei,ej,'incident noncollinearity',det.sign()))
                continue
            signs=[orient(P[a],P[b],P[c]).sign(),orient(P[a],P[b],P[d]).sign(),
                   orient(P[c],P[d],P[a]).sign(),orient(P[c],P[d],P[b]).sign()]
            if signs[0] and signs[0]==signs[1]:
                proofs.append((ei,ej,'strict side of first line',signs[0]));continue
            if signs[2] and signs[2]==signs[3]:
                proofs.append((ei,ej,'strict side of second line',signs[2]));continue
            boxes=[]
            for k in range(2):
                ab=Interval(min(P[a][k].lo,P[b][k].lo),max(P[a][k].hi,P[b][k].hi))
                cd=Interval(min(P[c][k].lo,P[d][k].lo),max(P[c][k].hi,P[d][k].hi))
                boxes.append(separated(ab,cd))
            if any(boxes):proofs.append((ei,ej,'disjoint coordinate projections',boxes.index(True)));continue
            raise ValueError('Nonintersection not certified: '+str((ei,ej,signs)))
    return {'eta_interval':str(eta),'sqrt3_interval':str(r3),'sqrt19_interval':str(r19),
            'vertices':len(P),'edges':len(edges),'vertex_pairs':len(P)*(len(P)-1)//2,
            'segment_pair_certificates':proofs}

def certify():
    result=geometry_certificate()
    result.update({'status':'PASS',
        'coefficient_field':'Q(sqrt(3),sqrt(19))',
        'coefficient_basis':['1','sqrt(3)','sqrt(19)','sqrt(57)'],
        'F0':[str(x) for x in F0],
        'F1':[str(x) for x in F1],
        'amplitude_identity':'A(eta)=(F0+F1*eta+2*F0*eta^2)/(1+eta^2)',
        'exact_zero_definition':'Unique root of 2*F0*eta^2+F1*eta+F0 in (-17/500,-33/1000)',
        'geometric_statement':'All 11 vertices are distinct; incident edges meet only at their common vertex; nonincident segments are disjoint.'})
    return result

if __name__=='__main__':
    try:
        print(json.dumps(certify(),indent=2))
    except Exception as error:
        print(json.dumps({'status':'FAIL','error_type':type(error).__name__,'error':str(error)},indent=2))
        sys.exit(1)
