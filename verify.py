"""Numerical checks for 'Latin squares one symbol at a time' (exact arithmetic)."""
import random, itertools, sys
from fractions import Fraction as F
from math import factorial as f, comb, sqrt, pi, e
random.seed(7)

def Phi(k,ee,n):
    """Phi^{(k)}_e(n) = sum_j j! [s^{n-e-j}] (1-qs)(1-s)^{-(k-2)n}(1+qs)^{-2j-1}"""
    m=n-ee; q=k-1; N=(k-2)*n; tot=0
    if m<0: return 0
    if N>0: A=[comb(N+i-1,i) for i in range(m+1)]
    elif N==0: A=[1]+[0]*m
    else: A=[(-1)**i*comb(-N,i) for i in range(m+1)]
    A=[A[i]-(q*A[i-1] if i else 0) for i in range(m+1)]
    for j in range(m+1):
        p=m-j
        tot+=f(j)*sum(A[p-i]*(-q)**i*comb(2*j+i,i) for i in range(p+1))
    return tot

def rand_graph(n,k):
    while True:
        rows=[]
        for _ in range(k):
            for t in range(4000):
                p=list(range(n)); random.shuffle(p)
                if all(p[i]!=r[i] for r in rows for i in range(n)): rows.append(p); break
            else: break
        if len(rows)==k: return rows

def matchpoly(rows,n):
    """matching numbers m_j of the forbidden graph"""
    adj=[sorted(r[i] for r in rows) for i in range(n)]
    d={0:[1]}
    for i in range(n):
        nd={}
        for S,v in d.items():
            w=nd.setdefault(S,[]); 
            for a,c in enumerate(v):
                while len(w)<=a: w.append(0)
                w[a]+=c
            for c0 in adj[i]:
                if not S>>c0&1:
                    w=nd.setdefault(S|1<<c0,[])
                    for a,c in enumerate(v):
                        while len(w)<=a+1: w.append(0)
                        w[a+1]+=c
        d=nd
    m=[0]*(n+1)
    for v in d.values():
        for a,c in enumerate(v): m[a]+=c
    return m
def D(m,n): return sum((-1)**j*m[j]*f(n-j) for j in range(n+1))

def leafless(rows,n,maxe):
    """sum of w(H) by number of edges, brute force over edge subsets"""
    E=[(i,n+r[i]) for r in rows for i in range(n)]
    Z=[0]*(maxe+1)
    for t in range(maxe+1):
        for S in itertools.combinations(E,t):
            dg={}
            for a,b in S: dg[a]=dg.get(a,0)+1; dg[b]=dg.get(b,0)+1
            if all(x>1 for x in dg.values()):
                w=(-1)**(t-len(dg))
                for x in dg.values(): w*=x-1
                Z[t]+=w
    return Z
def Zpoly(m,n,k,top):
    """Z_G from the matching numbers: (1-s)^{(k-2)n}(1+qs)^{2n} M(-s/(1+qs)^2)"""
    q=k-1; out=[0]*(top+1); N=(k-2)*n
    for j in range(min(n,top)+1):
        ex=2*n-2*j
        P=[comb(ex,i)*q**i for i in range(top+1)]
        R=[(-1)**i*comb(N,i) for i in range(top+1)]
        for a in range(top+1-j):
            out[a+j]+=(-1)**j*m[j]*sum(P[i]*R[a-i] for i in range(a+1))
    return out
def q4(rows,n):
    adj=[set(r[i] for r in rows) for i in range(n)]
    return sum(comb(len(adj[i]&adj[j]),2) for i in range(n) for j in range(i))
def words(rows,n):
    k=len(rows); inv=[[0]*n for _ in rows]
    for a in range(k):
        for i in range(n): inv[a][rows[a][i]]=i
    t=0
    for a,b,c,d in itertools.product(range(k),repeat=4):
        if a!=b and b!=c and c!=d and d!=a:
            t+=sum(inv[d][rows[c][inv[b][rows[a][i]]]]==i for i in range(n))
    return t
if __name__=='__main__':
    ok=True
    for k,n in [(2,4),(2,5),(3,4),(3,5),(4,5)]:
        for _ in range(3):
            R=rand_graph(n,k); m=matchpoly(R,n); Z=leafless(R,n,min(n,6))
            ok&= Zpoly(m,n,k,min(n,6))==Z
            ok&= D(m,n)==sum(Z[t]*Phi(k,t,n) for t in range(n+1)) if n<=6 else True
    print('leafless expansion + formula for D (brute force):',ok)
    ok=True
    for k in (2,3,4,5):
        for n in range(max(k+1,6),13):
            R=rand_graph(n,k); m=matchpoly(R,n); Z=Zpoly(m,n,k,n)
            ok&= D(m,n)==sum(Z[t]*Phi(k,t,n) for t in range(n+1)) and 4*q4(R,n)==words(R,n) and Z[4]==q4(R,n) and Z[1:4]==[0]*3 and Z[5]==0
            # tree coefficients: expand mu_G in A_r, compare with theorem
            N=2*n; q=k-1
            pol=[0]*(N+1)
            for j in range(n+1): pol[N-2*j]=(-1)**j*m[j]
            A=[[1],[0,1],[-k,0,1]]
            for r in range(3,N+1):
                a=[0]+A[-1]; b=A[-2]
                A.append([a[i]-(q*b[i] if i<len(b) else 0) for i in range(len(a))])
            c=[0]*(N+1); p=pol[:]
            for r in range(N,-1,-1):
                c[r]=p[r]; p=[p[i]-c[r]*(A[r][i] if i<=r else 0) for i in range(len(p))]
            M=(k-2)*n+1
            B=[comb(M+i-1,i) for i in range(n+1)]; B=[B[i]-(q*B[i-1] if i else 0) for i in range(n+1)]
            th=[sum(Z[i]*B[j-i] for i in range(j+1)) for j in range(n+1)]
            ok&= th==[c[N-2*j] for j in range(n+1)] and min(c)>=0
    print('D formula, 4-cycle words, tree coefficients and positivity, n<=12, k<=5:',ok)
    # consecutive ratios
    Dn=lambda n: sum((-1)**j*comb(n,j)*f(n-j) for j in range(n+1))
    U=lambda s: 2 if s==0 else sum((-1)**j*2*s*comb(2*s-j,j)*f(s-j)//(2*s-j) for j in range(s+1))
    R3=lambda n: sum(comb(n,j)*Dn(j)*Dn(n-j)*U(abs(n-2*j)) for j in range(n+1))//2
    print('Phi^(2)_e(n)=U_{n-e}:',all(Phi(2,t,n)==U(n-t) for n in range(4,15) for t in range(0,n)))
    print('k=2: n^4(L(3,n)/(L(2,n)Phi)-1) -> 1/2')
    for n in (8,20,40,80,160): print('  ',n,float((F(R3(n),Dn(n)*Phi(2,0,n))-1)*n**4))
    K4=dict(zip(range(4,18),[4,56,6552,1293216,420909504,207624560256,147174521059584,143968880078466048,188237563987982390784,320510030393570671051776,695457005987768649183581184,1888143905499961681708381310976,6314083806394358817244705266941952,25655084790196439186603345691314159616]))
    print('k=3: same with limit 9/2')
    for n in (8,10,12,14,16,17): 
        r4=K4[n]*f(n-1)//f(n-4)  # L(4,n)/n!
        print('  ',n,float((F(r4,R3(n)*Phi(3,0,n))-1)*n**4))
    for k in (2,3,4,5,6): print('Phi^(k)_0 e^k/n!, n=20,60:',k,[Phi(k,0,n)*e**k/f(n) for n in (20,60)], 'Phi4/Phi0*n^4',float(F(Phi(k,4,60),Phi(k,0,60)))*60**4)
    # monotonicity in q
    for k,n in ((3,10),(3,12),(4,12),(3,14)):
        d={}
        for _ in range(250 if n<14 else 60):
            R=rand_graph(n,k); d.setdefault(q4(R,n),set()).add(D(matchpoly(R,n),n))
        ks=sorted(d); print(k,n,'intervals disjoint/increasing:',all(max(d[a])<min(d[b]) for a,b in zip(ks,ks[1:])),[(a,min(d[a]),max(d[a])) for a in ks][:6])
