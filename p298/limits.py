"""Reference implementation: x is ALWAYS the retained component fraction."""
import numpy as np

def orient(curve, first, second, retained):
    if first==second or retained not in (first,second):
        raise ValueError('ambiguous retained component')
    g=np.asarray(curve,float)
    if g.shape!=(513,) or not np.isfinite(g).all():
        raise ValueError('invalid liquid grid')
    return (g if first==retained else g[::-1]).copy()

def vertices(g):
    h=[]
    for i,v in enumerate(g):
        while len(h)>1:
            a,b=h[-2:]
            if (v-g[b])*(b-a)>(g[b]-g[a])*(i-b): break
            h.pop()
        h.append(i)
    mask=np.zeros(len(g),bool)
    mask[h]=True
    return mask

def limit(g,partner,fixed):
    y=g.copy()
    y[[0,-1]]=np.minimum(0,[partner,fixed])
    m=vertices(y)&vertices(g)
    m[[0,-1]] &= np.array([partner,fixed])>=0
    q=m[1:]&m[:-1]
    return int(q.argmax()) if (q & ~np.r_[False,q[:-1]]).sum()==1 else -1

def four(old,new,b,c,a):
    return [limit(g,s,a) for g in [old,new] for s in [b,c]]

if __name__=='__main__':
    x=np.arange(1,512)/512
    old=np.r_[0,x*np.log(x)+(1-x)*np.log(1-x),0]
    new=old.copy()
    new[1:-1]-=x*(1-x)*x
    for k in range(9):
        a,b,c=-0.3,-0.6-k/100,-0.85
        baseline=four(old,new,b,c,a)
        assert min(baseline)>0
        for i in (False,True):
            for j in (False,True):
                def at(g,name,flip):
                    return orient(g[::-1],name,'A','A') if flip else orient(g,'A',name,'A')
                assert baseline==four(at(old,'B',i),at(new,'C',j),b,c,a)
    print('All 36 orientation tests passed.')
