from decimal import Decimal as D, getcontext
getcontext().prec=53
def solve(f,x):
    h=D('1e-30')
    for _ in range(15):
        y=f(x)
        if max(map(abs,y))<D('1e-26'):return x
        n=len(x)
        J=[[(a-b)/h for a,b in zip(f(x[:i]+[x[i]+h]+x[i+1:]),y)] for i in range(n)]
        M=[list(t)+[-b] for t,b in zip(zip(*J),y)]
        for j in range(n):
            k=max(range(j,n),key=lambda k:abs(M[k][j]))
            M[k],M[j]=M[j],M[k]
            M[j]=[a/M[j][j] for a in M[j]]
            for i in range(n):
                if i!=j:M[i]=[a-M[i][j]*b for a,b in zip(M[i],M[j])]
        x=[v+m[-1] for v,m in zip(x,M)]
    raise ValueError('no convergence')
def H(q,m):
    d=1-q[-1]; ends=[]
    for u,v,b in reversed(list(zip([0]+q,q,m))):
        e=d+b*(v-u)
        ends.append(((e/d).ln()/b**2-(v-u)/(b*e),(v-u)/(e*d)))
        d=e
    a=c=u=0; out=[]
    for v,(s,t) in zip(q,reversed(ends)):
        a+=c*(v-u)+s;c+=t;u=v;out.append((a,c))
    return out
def single(x):
    q=[1-v for v in x[:3]]
    out=[]
    for z,(a,b) in zip(q,H(q,[D(i)/4 for i in (1,2,3)])):
        for p,v in zip([4,4000,10**9],x[3:]):
            a-=v*z**p;b-=v*p*z**(p-1)
        out.extend([a,b*(1-z)])
    return out
x=solve(single,list(map(D,['.108','.000025','.0000000000653','21','29','22'])))
assert max(map(abs,single(x))) < D('1e-26')
assert 1 > x[0] > x[1] > x[2] > 0 and min(x[3:]) > 0
for gap,shown in zip(x,['.10832','2.505e-5','6.526e-11']):
    assert gap.quantize(D(shown)) == D(shown)
print('gaps and coefficients',*(float(z) for z in x))
L=list(map(D,['.15','.35','.50']));m=list(map(D,['.2','.5','.8']))
def joint(x):
    F=[]
    h=[H(x[3*i:3*i+3],m) for i in range(3)]
    for j in range(3):
        q=x[j:9:3];z=sum(a*b for a,b in zip(L,q))
        cubes=sum((v+z)**3 for v in q)
        F.append(sum(l*(k[j][0]-a*v**4)-D('.0001')*(v+z)**4 for l,k,a,v in zip(L,h,x[9:],q)))
        F.extend(l*(k[j][1]-4*a*v**3)-D('.0004')*((v+z)**3+l*cubes) for l,k,a,v in zip(L,h,x[9:],q))
    return F
r=D('4.116')
q=[r/(r+v) for v in m]
x=solve(joint,[v if j>=i else D(0) for i,v in enumerate(q) for j in range(3)]+[1/(4*v*v*(1-v)*(1-v+b*v)) for v,b in zip(q,m)])
assert max(map(abs,joint(x))) < D('1e-26') and min(x[9:]) > 0
assert all(0 < x[i] < x[i+1] < x[i+2] < 1 for i in (0,3,6))
print('min increment',float(min(x[i]-(x[i-1] if i%3 else 0) for i in range(9))))
