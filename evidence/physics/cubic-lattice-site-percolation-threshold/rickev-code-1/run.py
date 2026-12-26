"""Offline certificate for cubic site percolation, dyadic witness and finite error bounds.
The comparison and tensor-train idea originate in qadmium #334010,
building on treybeathard-jpg #303134. New rules, optimization, independent
component transform and enumeration. Three initial witnesses adapted
from qadmium (Apache-2.0, see README for attribution and changes).
"""
# Open-layer transfer using finite differences on components followed by
# a subset sum on all masks. The output is stored as signed integers mod 2^64
# during the second transform. See the accompanying error argument.
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from fractions import Fraction
import time, itertools, json, base64, lzma, resource, math
begin=time.monotonic()
def log(*parts):
    print(round(time.monotonic()-begin,3),*parts,flush=True)
B=np.arange(65536,dtype=np.int32)
bits=((B[:,None]>>np.arange(16))&1).astype(np.int32)
counts=bits.sum(1)
N=len(B)
def layer_plan():
    neighbours=[sum(1<<j for j in range(16) if abs(j%4-i%4)+abs(j//4-i//4)==1) for i in range(16)]
    cc=[None]*N
    cc[0]=[0]
    groups={1:[0]}
    for y in range(1,N):
        c=left=y&-y
        while left:
            bit=left&-left
            left-=bit
            new=neighbours[bit.bit_length()-1]&y&~c
            left|=new
            c|=new
        low=cc[y^c]
        cc[y]=low+[m|c for m in low]
        groups.setdefault(len(cc[y]),[]).append(y)
    assert set(groups)=={1<<i for i in range(9)}
    rings=[]
    used=0
    source=[]
    heads=[]
    degree=[]
    for n,ids in sorted(groups.items()):
        masks=np.asarray([cc[x] for x in ids],dtype=np.int32)
        new=used+masks.size
        rings.append((used,new,n))
        used=new
        source.append((masks^np.asarray(ids,dtype=np.int32)[:,None]).ravel())
        heads.append(masks.ravel())
        degree.append(np.repeat(counts[ids],n))
    union=np.concatenate(heads)
    cnt=np.bincount(union)
    assert used==536453 and cnt.min()>0 and cnt.max()==65536
    start=np.r_[0,np.cumsum(cnt)[:-1]]
    order=union.argsort(kind='stable')
    return rings,np.concatenate(source),np.concatenate(degree),order,start

class Transfer:
    def __init__(self,plan,p):
        rings,source,degree,order,start=plan
        self.rings=rings
        self.source=source.astype(np.intp)
        self.order=order
        self.start=start
        ex=[p**i*(1-p)**(16-i) for i in range(17)]
        assert max(ex)<Fraction(1,2048)
        self.ex=np.array([float(w) for w in ex])
        self.w=self.ex[degree]
        self.error=2.**-46
    def empty(self,v):
        # If X=0 is the only contributing reached set, all open sites
        # of the last layer must avoid the incoming mask.
        largest=np.abs(v).max()
        C=1.
        assert largest<=128
        while C<largest:C*=2.
        self.last_error=C*self.error
        coeff=np.array([[math.comb(i,j) for j in range(17)] for i in range(17)],np.int64)
        val=np.rint(v[None,:]*(self.ex*(2.**62/C))[:,None]).astype(np.int64)
        out=(coeff@val)*(C/2.**62)
        return out[16-counts]
    def apply(self,X,batch=4):
        C=1.
        largest=max(np.max(X),-np.min(X))
        assert np.isfinite(largest) and largest<=128
        while C<largest:C*=2.
        self.last_error=C*self.error
        ps,source,gathers=fast_order(self)
        w=(self.w[ps]*(2.**62/C))[:,None]
        for col in range(0,X.shape[1],batch):
            target=X[:,col:col+batch]
            b=target.shape[1]
            src=np.ascontiguousarray(target)
            z=np.take(src,source,axis=0,mode='clip')
            z*=w
            # One unit of spacing: the same integer rounding as in the unfused transform.
            z+=1.5*2.**52
            v=z.view(np.uint64)
            del z
            # The subset coordinate is now outermost within each ring.
            for a,h,n in self.rings:
                r=1
                while r<n:
                    temp=v[a:h].reshape(r,2,-1)
                    temp[:,1,:]-=temp[:,0,:]
                    r*=2
            del temp
            u=np.empty((N,b),np.uint64)
            # Separate disjoint groups by length, a power of two.
            for out,sub,c in gathers:
                y=np.take(v,sub,axis=0,mode="clip")
                while c>1:
                    a=y.reshape(2,-1)
                    a[0]+=a[1]
                    y=a[0]
                    c//=2
                u[out]=y.reshape(-1,b)

            del v,y
            for i in range(16):
                t=u.reshape(-1,2,(1<<i)*b)
                t[:,1,:]+=t[:,0,:]
            target[:]=u[::-1].view(np.int64)*(C/2.**62)
        return X

_layout=None
def fast_order(T):
    # All transfers in this run have exactly one common geometric plan.
    global _layout
    if _layout is not None:
        assert _layout[0] is T.order
        return _layout[1]
    ps=np.arange(len(T.source))
    for a,h,n in T.rings:
        ps[a:h]=ps[a:h].reshape(-1,n).T.ravel()
    cnt=np.diff(np.r_[T.start,len(T.source)])
    inv=np.empty_like(ps)
    inv[ps]=np.arange(len(ps))
    gathers=[]
    for c in np.unique(cnt):
        assert c & (c-1)==0
        out=np.flatnonzero(cnt==c)
        ids=inv[T.order[T.start[out,None]+np.arange(c)]]
        gathers.append((out,ids.T.ravel(),c))
    _layout=(T.order,(ps,T.source[ps],gathers))
    return _layout[1]

def geometry():
    sq=np.arange(16).reshape(4,4)
    side=[sq[0],sq[:,-1],sq[-1],sq[:,0]]
    ports=np.array([bits[:,a]@np.array([1,2,4,8]) for a in side])
    edge=[sum(1<<int(i) for i in a) for a in side]
    mats=[]
    group=[]
    for y in [sq,sq[::-1]]:
        for k in range(4):
            pi=np.rot90(y,k).ravel()
            perm=bits@(1<<pi)
            mats.append(perm)
            group.append([edge.index(int(perm[j])) for j in edge])
    mats=np.array(mats,np.int32)
    codes,idx=np.unique(mats.min(axis=0),return_inverse=True)
    assert len(codes)==8548
    return ports,mats,group,codes,idx,mats.argmin(axis=0)
PORT,PERM,GROUP,CODES,CLASS,ORIENT=geometry()
IN=CODES[1:]

def digits(n,k):
    return np.array(list(itertools.product(range(n),repeat=k)),np.int32)

class Indices:
    def __init__(self,n,odd=False):
        self.n=n
        pos=n**np.arange(3,-1,-1)
        self.map=np.array([digits(n,4)@pos[g] for g in GROUP],np.int32)
        self.action=self.map.argmin(axis=0)
        self.fixed,self.num=np.unique(self.map.min(axis=0),return_inverse=True)
        self.local=[(i,np.flatnonzero(self.action==i)) for i in range(8)]
        self.sign=None
        if n>7 and odd:
            self.sign=np.ones_like(self.map,dtype=np.int8)
            table=digits(n,4)
            flip=np.array([int(f'{i:04b}'[::-1],2) for i in range(16)])
            for g,G in enumerate(GROUP):
                for i,j in enumerate(G):
                    target=PORT[j,PERM[g]]
                    if np.array_equal(target,PORT[i]):continue
                    assert np.array_equal(target,flip[PORT[i]])
                    self.sign[g,table[:,i]==7]*=-1
    def lift(self,X,block):
        Y=np.empty((len(block),self.n**4))
        for i,j in self.local:
            Y[:,j]=X[np.ix_(PERM[i,block],self.num[j])]
            if self.sign is not None:Y[:,j]*=self.sign[i,j]
        return Y
    def spread(self,Y):
        X=np.empty((N,len(self.fixed)))
        for i in range(8):
            b=np.flatnonzero(ORIENT==i)
            X[b]=Y[np.ix_(CLASS[b],self.map[i,self.fixed])]
            if self.sign is not None:X[b]*=self.sign[i,self.fixed]
        return X

from functools import lru_cache

@lru_cache(maxsize=3)
def predictors(k):
    def dist(i,j):
        return (i//4-j//4)**2+(i%4-j%4)**2
    table=[[]]
    for i,w in enumerate(map(int,IN),1):
        ids=[t for t in range(16) if (w>>t)&1]
        if len(ids)<k:
            table.append([])
            continue
        a,b=max(itertools.combinations(ids,2),key=lambda p:dist(*p))
        bits=[1<<a,1<<b]
        if k==3:
            t=max((j for j in ids if j not in (a,b)),key=lambda j:dist(a,j)*dist(b,j))
            bits.append(1<<t)
        y=[(int(CLASS[w^sum(c)]),1 if r%2 else -1)
           for r in range(1,k+1) for c in itertools.combinations(bits,r)]
        assert all(j<i for j,s in y)
        table.append(y)
    return table

@lru_cache(maxsize=32)
def entries(key):
    data=lzma.decompress(base64.b85decode(BLOBS[key]))
    val=np.frombuffer(data,'u1',3*8547,offset=1).reshape(3,-1).T@np.array([1,256,65536],np.int64)
    ref,k,e=RELATIVE[key]
    assert k in (0,2,3) and 0<=e<=23
    v=[0]+(np.where((val&1)==0,val//2,-(val+1)//2)<<e).tolist()
    if k:
        for i,row in enumerate(predictors(k)):
            v[i]+=sum(v[j]*s for j,s in row)
    a=np.array(v[1:],np.int64)
    return a if ref is None else a+entries(ref)

def decode(key):
    data=lzma.decompress(base64.b85decode(BLOBS[key]))
    d=int(data[0])
    assert 1<=d<=8
    A=entries(key)
    assert np.all((0<=A)&(A<2**24))
    policy=np.frombuffer(data,'u1',8547,offset=1+3*8547)
    assert policy.max()<16
    A=np.r_[0,A][CLASS]
    assert 0<A[-1]<=A.max()<2**24
    raw=np.frombuffer(data,'<i4',offset=1+4*8547).astype(np.int64)
    shift=int(raw[0])
    flip=[int(f'{i:04b}'[::-1],2) for i in range(16)]
    _,idx=np.unique(np.minimum(np.arange(16),flip),return_inverse=True)
    Z=[]
    at=1
    for a,b in [(1,d),(d,d),(d,d),(d,1)]:
        if key in SIGNED:
            assert d==6
            v=raw[at:at+16*a*b].reshape(16,a,b)
            at+=16*a*b
            parity=1-2*((np.arange(a)[:,None]==5)^(np.arange(b)[None,:]==5)).astype(int)
            assert np.array_equal(v[flip],v*parity)
            Z.append(v)
        else:
            Z.append(raw[at:at+10*a*b].reshape(10,a,b)[idx])
            at+=10*a*b
    assert at+9==len(raw)
    t=raw[at:]/65536.
    assert np.all((0<=t)&(t<=1))
    # Exact check of all side labels using Python integers.
    left=Z[0][None,:].astype(object)@Z[1][:,None].astype(object)
    right=Z[2][None,:].astype(object)@Z[3][:,None].astype(object)
    prod=(left.reshape(256,d)@right.reshape(256,d).T).T.ravel()
    Q=2**29
    label=(Q-shift)*(Q**3)-prod
    gap=A.astype(object)*2**(116-24)-label
    assert label[16:].min()>=0 and gap[16:].min()>=0
    adjust=np.array([(int(x)>>72) for x in label[:16]],np.int64)/2.**44
    assert np.abs(adjust).max()<=16
    loss=np.zeros(N)
    loss[16:]=np.array(gap[16:],float)/2.**116
    return A/2.**24,shift/Q,[v/Q for v in Z],adjust,policy,t,loss

def cores(data,p,back,pair):
    A,shift,z,corr,policy,_,_=data
    d=z[0].shape[2]
    n=d+2
    empty=(np.arange(16)==0)
    head=np.zeros((16,5 if policy.any() else 3,n))
    head[:,0,0]=1.
    for offset in range(1,head.shape[1],2):
        take=~empty if offset==3 else (np.arange(16)&6)!=0
        if pair and offset==1: take[[2,4]]=False
        head[:,offset,0]=shift
        head[:,offset,1]=corr-take*A[:16]
        head[:,offset,2:]=z[0][:,0,:]
        head[:,offset+1,1]=~take
    chain=[head]
    for v in z[1:3]:
        m=np.zeros((16,n,n))
        m[:,0,0]=1.
        m[:,1,1]=empty
        m[:,2:,2:]=v
        chain.append(m)
    chain.append(np.concatenate([np.ones((16,1)),empty[:,None],z[3][:,:,0]],axis=1)[:,:,None])
    if back:
        # Optional bridges from the second layer. The extra row is
        # the change to the closed-or-rejected factor when the
        # first-layer trace is empty and the two middle sites are fresh.
        n=chain[1].shape[1]
        m=np.zeros((16,n+1,n))
        m[:,:n,:]=chain[1]
        for r in range(16):
            if not (r&6): continue
            for j in range(d):
                change=Fraction(0)
                for k in range(d):
                    delta=p*p*(Fraction(z[0][6,0,k])-Fraction(z[0][0,0,k]))
                    for bit in (2,4):
                        if r&bit:
                            delta+=p*(1-p)*(Fraction(z[0][bit,0,k])-Fraction(z[0][0,0,k]))
                    change+=delta*Fraction(z[1][r,k,j])
                assert abs(change)<16
                m[r,n,j+2]=(int(change*2**44))/2.**44
        head2=np.zeros((16,6,n+1))
        head2[:,:5,:n]=head
        head2[0,5,n]=1.
        chain[0]=head2
        chain[1]=m
    return chain

MIDDLE=np.array([96,1088,1536,544])
def evaluate(plan,p,data,back,pair,odd=False):
    A,_,_,_,policy,t,_=data
    mats=cores(data,p,back,pair)
    n=mats[1].shape[1]
    k=mats[0].shape[1]
    layout=[Indices(m.shape[1],odd) for m in mats]
    final=layout[0]
    types=digits(3,4)
    selected=(types[:,None,:]+2*(types[:,None,:]!=0)*
              ((policy[:,None]>>np.arange(4))&1))@(k**np.arange(3,-1,-1))
    transfer=Transfer(plan,p)
    peaks=np.zeros(4)
    terr=np.zeros(4)
    table=[]
    for item,top in enumerate((np.ones(N),1.-A,(B==0)*1.)):
        X=None
        for h in range(3,-1,-1):
            wanted=layout[h]
            peaks[h]=max(peaks[h],1. if X is None else X.max(),0. if X is None else -X.min())
            if h==3 and item==2:
                Y=np.ones((1,1))
                for side in range(4):
                    m=mats[h][[0]]
                    Y=(m@Y.reshape(1,1,-1)).transpose(0,2,1).reshape(1,-1)
                X=transfer.empty(Y[0,wanted.fixed])
                terr[h]=max(terr[h],transfer.last_error)
                continue
            Y=np.empty((len(CODES),wanted.n**4))
            # Orbit representatives only for the four small dense products.
            for j in range(0,len(CODES),768):
                r=CODES[j:j+768]
                y=top[r,None] if X is None else layout[h+1].lift(X,r)
                for side in range(4):
                    m=mats[h][PORT[side,r]]
                    if back and h==0:
                        m[(r&MIDDLE[side])!=0,5,:]=0.
                    y=(m@y.reshape(len(r),m.shape[2],-1)).transpose(0,2,1).reshape(len(r),-1)
                Y[j:j+len(r)]=y
            del X
            X=wanted.spread(Y)
            del Y
            transfer.apply(X)
            terr[h]=max(terr[h],transfer.last_error)
        temp=X[PERM[final.action[selected],IN],final.num[selected]]
        if back:
            for a in range(1,16):
                axes=np.flatnonzero((a>>np.arange(4))&1)
                ix=np.flatnonzero((types[:,axes]==1).all(axis=1))
                iy=np.flatnonzero(((PORT[axes][:,IN]&6)==0).all(axis=0))
                block=np.ix_(ix,iy)
                idx=selected[block].copy()
                for j in axes:
                    idx+=(4-2*((policy[iy].astype(np.int32)>>int(j))&1))*k**(3-int(j))
                temp[block]+=X[PERM[final.action[idx],IN[iy]],final.num[idx]]
        table.append(temp)
        del temp
        del X
    # Propagate absolute radii. Use exact symmetry of the target tensors.
    radii=np.zeros(N)
    for h in range(3,-1,-1):
        m=mats[h]
        norm=np.max(np.sum(np.abs(m),axis=2),axis=1)
        assert np.all((norm>=1.)&(norm<=16.))
        gain=np.prod(norm[PORT],axis=0)
        spread=1.01*gain*(radii+100*n*2.**-53*max(1.,peaks[h]))
        assert 0<spread.min()<=spread.max()<1
        z=transfer.apply(spread[:,None].copy())[:,0]
        upper=1.01*(np.maximum(z,0.)+transfer.last_error+terr[h])
        radii=upper[PERM].max(axis=0)
    vals=np.array(table).reshape(243,len(IN))
    cols=3**np.arange(3,-1,-1)
    singles=(vals[cols],vals[2*cols])
    # I=1 has an extra square symmetry. We average the two orientations.
    # After an axis exchange the exit at the first layer stays fresh,
    # and an ignored direction is integrated out with its constant factor.
    if t.max()>0.:
        assert list(IN[:9])==[1,2,3,5,6,7,9,11,15]
        early=vals[:,:9].reshape((3,)*5+(9,))
        side=np.broadcast_to(early[:,0:1,:,:,:,:].transpose(3,1,2,0,4,5),early.shape)
        mix=(1.-t)*early+t*side
        mix[...,0]=.5*(mix[...,0]+mix[...,0].transpose(0,4,3,2,1))
        vals[:,:9]=mix.reshape(243,9)
    if back:return vals,16*radii[IN].max()+2.**-35,singles
    return vals,radii[IN].max()+2.**-40,singles

STATES=digits(3,5)
def contexts():
    # For every graph, target set S and allowed set K find the union L
    # of the components in K meeting S. Store L, or 32 if L hits V.
    sets=np.arange(32,dtype=np.uint8)
    K=sets[None,:]
    front=sets[1:,None]&K
    rows=[]
    def unique(x):
        return np.unique(x.reshape(-1,32).copy().view('V32')).view('u1').reshape(-1,32)
    for graph in range(1024):
        adj=sets.copy()
        for bit,(i,j) in enumerate(itertools.combinations(range(5),2)):
            if graph>>bit&1:
                adj|=((sets>>i&1)<<j)|((sets>>j&1)<<i)
        L=front
        for _ in range(4):
            L=adj[L]&K
        rows.append(unique(np.where((L&sets[:,None,None])!=0,32,L).astype('u1')))
    patterns=unique(np.concatenate(rows))
    bit=1<<np.arange(5)
    connected=patterns[:,(STATES>0)@bit]
    assert len(patterns)==28652
    return ((connected&(32+((STATES==2)@bit)))!=0).astype(np.float64)

# Arbitrary movement through all 4 layers via signed source weights.
class Cross:
    def __init__(self,width=4,height=4,perp=None):
        w=width
        n=width*height
        self.n=n
        M=1<<n
        self.cells=range(M)
        near=[sum(1<<j for j in range(n) if abs(j%w-i%w)+abs(j//w-i//w)==1) for i in range(n)]
        allc=[()]
        deg=np.zeros(M,np.int32)
        for mask in range(1,M):
            z=left=mask&-mask
            while left:
                t=left&-left
                b=near[t.bit_length()-1]&mask&~z
                z|=b
                left=(left^t)|b
            allc.append((z,)+allc[z^mask])
            deg[mask]=mask.bit_count()
        self.comp=allc
        self.deg=deg
        # The source has label zero. Other components have labels 1,2,...
        # in order of first appearance. A state can have no surviving source.
        @lru_cache(None)
        def ways(n,r):
            if n==0:return 1
            return r*ways(n-1,r)+ways(n-1,r+1)
        @lru_cache(None)
        def states(c):
            z=np.empty((ways(c,1),c),np.int8)
            def visit(i,r,k):
                if i==c:return k+1
                for m in range(r+1):
                    end=k+ways(c-i-1,r+(m==r))
                    z[k:end,i]=m
                    k=visit(i+1,r+(m==r),k)
                    assert k==end
                return k
            assert visit(0,1,0)==len(z)
            return z
        @lru_cache(None)
        def redirect(c,joined,select):
            # Collapse all connected old components meeting the new site.
            X=states(c)
            l=len(X)
            new=11
            merge=np.zeros(l,np.int32)
            for i in joined:merge|=1<<X[:,i].astype(np.int32)
            tag=np.where(merge&1,0,new).astype(np.int8)
            ren=np.zeros((12,l),np.int8)
            rank=np.zeros(l,np.int32)
            a=np.arange(l)
            r=np.ones(l,np.int8)
            d=len(select)
            for i,t in enumerate(select):
                if t<0:g=tag
                else:
                    g=X[:,t]
                    if joined:g=np.where((merge>>g)&1,tag,g)
                old=ren[g,a]
                fresh=(old==0)&(g!=0)
                label=np.where(fresh,r,old)
                ren[g,a]=label
                spans=np.array([0]+[ways(d-i-1,k) for k in range(1,i+2)],np.int32)
                rank+=spans[r]*label
                r+=fresh
            assert rank.max()<ways(d,1)
            return rank
        def layout(k):
            low=(1<<k)-1
            cc=[allc[y&low]+allc[y&~low] for y in range(M)]
            count=np.array([ways(len(c),1) for c in cc],np.int32)
            offset=np.r_[np.int32(0),np.cumsum(count,dtype=np.int32)]
            assert 0<offset[-1]<8000000 and max(map(len,cc))<=9
            return cc,offset
        cur,self.base=layout(0)
        start=self.base
        self.plans=[]
        cards=np.array([len(j) for j in allc],np.int32)
        self.cards=cards
        self.hits=np.zeros(start[-1],np.int32)
        self.roots=[]
        for c in range(cards.max()+1):
            ids=np.flatnonzero(cards==c)
            m=np.array([allc[y] for y in ids],np.int32)
            draws=states(int(c))
            addr=start[ids,None]+np.arange(len(draws),dtype=np.int32)
            self.hits[addr]=(m@(draws==0).astype(np.int32).T)
            # Initially each not reached component has its own new label.
            flag=np.ones(len(draws),bool)
            for j in range(c):
                for i in range(j):flag&=(draws[:,j]==0)|(draws[:,j]!=draws[:,i])
            flat=np.flatnonzero(flag)
            masks=(draws[flat]==0).astype(np.int32)@(1<<np.arange(c,dtype=np.int32))
            assert np.array_equal(np.sort(masks),np.arange(1<<c))
            loc=addr[:,flat[np.argsort(masks)]]
            self.roots.append((ids,loc))
        assert np.bincount(self.hits)[1:].max()<100000
        if perp is not None:
            ps,funcs,tones=perp
            assert len(ps)==len(tones)==len(funcs)
            assert n==16
            steps=[]
            coords=list(range(16))
            remain=set(range(16,64))
            def around(j,k):
                return abs(j%4-k%4)+abs(j//4%4-k//4%4)+abs(j//16-k//16)==1
            keep=set(u for u in range(64) if u//4%4==0)
            for r in (7,6,5,11,10,15,14,9,13,4,8,12):
                for v in range(4*r,4*r+4):
                    remain.remove(v)
                    old=[i for i,w in enumerate(coords) if w not in keep and not any(around(w,t) for t in remain)]
                    assert len(old)==1
                    i=old[0]
                    touch=sum(1<<j for j,w in enumerate(coords) if around(w,v))
                    assert touch>>i&1
                    coords[i]=v
                    steps.append((i,touch,coords.copy()))
            assert set(coords)==keep
            # Reorder positions after the last insertion.
            perm=np.zeros(M,np.int32)
            for i,u in enumerate(coords):
                perm|=(((np.arange(M)>>i)&1)<<(4*(u//16)+u%4)).astype(np.int32)
            x=[self.initial(p,g,tone) for p,g,tone in zip(ps,funcs,tones)]
            live=np.flatnonzero(np.any(np.array(x)!=0.,axis=0)).astype(np.int32)
            x=[v[live] for v in x]
        else:
            steps=[(i,(1<<i)|(near[i]&((1<<i)-1)),None) for i in range(n)]
        for step,(i,touch,pts) in enumerate(steps):
            pos=1<<i
            if pts is None:
                nxt,end=layout(i+1)
            else:
                edges=[sum(1<<j for j,w in enumerate(pts) if around(w,v)) for v in pts]
                nxt=[()]
                for y in range(1,M):
                    z=left=y&-y
                    while left:
                        t=left&-left
                        b=edges[t.bit_length()-1]&y&~z
                        z|=b
                        left=(left^t)|b
                    nxt.append((z,)+nxt[z^y])
                counts=np.array([ways(len(c),1) for c in nxt],np.int32)
                end=np.r_[np.int32(0),np.cumsum(counts,dtype=np.int32)]
                assert 0<end[-1]<56000000 and max(map(len,nxt))<=9
            both=[]
            for filled in range(2):
                groups={}
                for y,a in enumerate(cur):
                    target=(y&~pos)|(filled<<i)
                    b=nxt[target]
                    joins=tuple(j for j,z in enumerate(a) if z&touch) if filled else ()
                    ids=[]
                    for z in b:
                        if z&pos:ids.append(-1)
                        else:
                            for j,u in enumerate(a):
                                if z&u:
                                    assert z&u==z
                                    ids.append(j)
                                    break
                            else:raise AssertionError
                    groups.setdefault((len(a),joins,tuple(ids)),[]).append(y)
                trans=np.empty(start[-1],np.int32)
                for key,source in groups.items():
                    mapping=redirect(*key)
                    idx=np.array(source,np.int32)
                    to=(idx&~pos)|(filled<<i)
                    here=start[idx,None]+np.arange(len(mapping),dtype=np.int32)
                    trans[here]=end[to,None]+mapping
                assert trans.min()>=0 and trans.max()<end[-1]
                if pts is None:
                    assert np.bincount(trans).max()<4096
                    both.append(trans)
                else:
                    both.append(trans[live])
                    del trans
            if pts is None:
                self.plans.append((*both,int(end[-1])))
            else:
                index=np.zeros(end[-1],np.int32)
                for t in both:index[t]=1
                live=np.flatnonzero(index).astype(np.int32)
                np.cumsum(index,out=index)
                index-=1
                for t in both:
                    t[:]=index[t]
                    assert np.bincount(t).max()<4096
                del index
                both=[t.astype(np.intp) for t in both]
                for j,y in enumerate(x):
                    p,tone=ps[j],tones[j]
                    opened=(p*Fraction(5,6) if pts[i]%4==3 else p) if tone==2 else (p*Fraction(10,11) if tone and (pts[i]//4)%4==3 else p)
                    x[j]=np.bincount(both[0],weights=y*float(1-p),minlength=len(live))+np.bincount(both[1],weights=y*float(opened),minlength=len(live))
                del y,both
                if step%4==3:log('perp',step+1,end[-1],len(live))
            cur,start=nxt,end
        if perp is not None:
            # Convert active sites in the current slot order to physical indices.
            hits=np.zeros(start[-1],np.int32)
            for c in range(cards.max()+1):
                ids=np.array([i for i,comp in enumerate(cur) if len(comp)==c],np.int32)
                if not len(ids):continue
                m=np.array([cur[y] for y in ids],np.int32)
                draws=states(int(c))
                addr=start[ids,None]+np.arange(len(draws),dtype=np.int32)
                hits[addr]=perm[m@(draws==0).astype(np.int32).T]
            assert max(map(len,cur))==cards.max() and np.bincount(hits)[1:].max()<100000
            self.values=[]
            for g,y in zip(funcs,x):
                self.values.append(self.finish(g,y,hits[live]))
        else:
            assert np.array_equal(start,self.base)
        states.cache_clear()
        redirect.cache_clear()
        ways.cache_clear()

    def initial(self,p,A,tone=False):
        M=1<<self.n
        assert np.isfinite(A).all() and np.abs(A).max()<=1.01
        P=np.array([float(p**i*(1-p)**(self.n-i)) for i in range(self.n+1)])
        cost=np.bincount(self.deg,weights=3**self.cards)
        assert sum(int(x)*p**i*(1-p)**(self.n-i) for i,x in enumerate(cost))<64
        x=np.zeros(len(self.hits))
        for c,(ids,addr) in enumerate(self.roots):
            words=self.hits[addr]
            val=np.ascontiguousarray(A[ids,None]-A[ids[:,None]^words])
            for j in range(c):
                t=val.reshape(-1,2,1<<j)
                t[:,1]-=t[:,0]
            root=P[self.deg[ids],None]
            if tone==2:
                tilt=np.array([float(Fraction(5,6)**j) for j in range(5)])
                root=root*tilt[self.deg[ids&0x8888],None]
            elif tone:
                tilt=np.array([float(Fraction(10,11)**j) for j in range(5)])
                root=root*tilt[self.deg[(ids>>12)&15],None]
            x[addr]=val*root
        return x
    def apply(self,p,A,layers=4):
        assert 1<=layers<=4
        x=self.initial(p,A)
        for _ in range(layers-1):
            for closed,opened,size in self.plans:
                x=np.bincount(closed,weights=x*float(1-p),minlength=size)+np.bincount(opened,weights=x*float(p),minlength=size)
        return self.finish(A,x,self.hits)

    def finish(self,A,x,hits):
        bins=np.bincount(hits,weights=x,minlength=1<<self.n)
        bins[0]=0
        for i in range(self.n):
            t=bins.reshape(-1,2,1<<i)
            t[:,1]+=t[:,0]
        return A[0]+(bins[-1]-bins[::-1])

@lru_cache(maxsize=1)
def connection():
    return Cross()


def tail_rows(plan,p,weight=None,transfer=None):
    T=Transfer(plan,p) if transfer is None else transfer
    indicator=np.eye(16)[PORT[0]]
    r4=T.apply(indicator.copy() if weight is None else indicator*weight[:,None])
    suffix=np.empty((N,16,16))
    for j in range(16):
        suffix[:,j,:]=T.apply(indicator[:,j,None]*r4)
    return T,suffix.reshape(N,256)
def extras(T,p,g,loss,raw=False,second=None):
    # loss indexed by r1 + 16*r2 + 256*r3 + 4096*r4
    a=loss.reshape(16,16,16,16).transpose(2,1,0,3).reshape(16,256,16)
    M=np.empty((N,17))
    for j in range(16):
        mask=np.flatnonzero(PORT[0]==j)
        m=g[mask]@a[j]
        M[mask,:16]=m
        M[mask,16]=0.
        if j&6:
            for z in (2,4):
                if j&z:M[mask,16]+=float(p*(1-p))*(m[:,z]-m[:,0])
            M[mask,16]+=float(p*p)*(m[:,6]-m[:,0])
    x=(T if second is None else second).apply(M)
    y=T.apply(np.column_stack((x[B,PORT[0]],x[:,16]*((PORT[0]==0)&((B&96)==0)))))
    u=y[:,0]+y[:,1]*((PORT[0]&6)==0)
    if raw:return u
    return np.stack([u[PERM[next(i for i,G in enumerate(GROUP) if G[j]==0),IN]] for j in range(4)])
# A layer response also depending on all missed components of Y.
def dynamic(self,z):
    # The unweighted table has a row for each Y, U (union of components).
    assert z.ndim==2 and len(z)==len(self.source)
    assert np.isfinite(z).all() and np.abs(z).max()<=2.
    C=2.
    w=(self.w*(2.**62/C))[:,None]
    target=np.empty((N,z.shape[1]))
    b=z.shape[1]
    z*=w
    np.rint(z,out=z)
    v=z.astype(np.int64).view(np.uint64)
    del z
    for a,h,n in self.rings:
        r=1
        while r<n:
            temp=v[a:h].reshape(-1,2,r*b)
            temp[:,1,:]-=temp[:,0,:]
            r*=2
    u=np.add.reduceat(np.take(v,self.order,axis=0,mode='clip'),self.start,axis=0,dtype=np.uint64)
    del v
    for i in range(16):
        t=u.reshape(-1,2,(1<<i)*b)
        t[:,1,:]+=t[:,0,:]
    target[:]=u[::-1].view(np.int64)*(C/2.**62)
    return target
def return_maps(T):
    # In a missed set U take all components meeting the indicated row seeds.
    mask=np.arange(N,dtype=np.int32)
    e=mask[:,None]&(1<<np.arange(4,dtype=np.int32))
    for k in range(16):
        e|=mask[:,None]&((e<<4)|(e>>4)|((e&0x7777)<<1)|((e&0xeeee)>>1))
    value=e&15
    a=np.empty_like(T.source)
    for lo,hi,n in T.rings:
        a[lo:hi]=T.source[lo:hi].reshape(-1,n)[:,::-1].ravel()
    code=(value[a]@np.array([16,256,4096,65536],np.int32))+(T.source&15)
    maps,num=np.unique(code,return_inverse=True)
    rho=np.broadcast_to(maps[:,None]&15,(len(maps),16)).copy()
    for j in range(4):
        rho[:,(np.arange(16)&(1<<j))!=0]|=(maps[:,None]>>(4+4*j))&15
    return rho,num
def return_plan(T,weight=None,final=None):
    rho,index=return_maps(T)
    nextrow=rho[index]
    log('side maps',len(rho))
    sel=np.arange(len(index))
    m=np.eye(16)[PORT[0]]
    r4=(T if final is None else final).apply(m if weight is None else m*weight[:,None])
    r3=np.empty((N,16,16))
    for a in range(16):
        z=np.zeros((len(index),16))
        z[sel,nextrow[:,a]]=r4[T.source,a]
        r3[:,:,a]=dynamic(T,z)
    log('last rows')
    return rho,index,r3.reshape(N,256)
def return_value(T,back,A,raw=False,second=None):
    rho,index,r3=back
    gate=A.copy()
    gate[:16]=0.
    z=np.empty((len(index),len(rho)))
    v=np.arange(256,dtype=np.int32)
    for i,mp in enumerate(rho):
        ids=np.flatnonzero(index==i)
        row=mp[v>>4]
        payoff=gate[rho[:,row]+16*row+256*(v>>4)+4096*(v&15)]
        z[ids]=r3[T.source[ids]]@payoff.T
    r2=np.concatenate([dynamic(T if second is None else second,z[:,i:i+14].copy()) for i in range(0,len(rho),14)],axis=1)
    g=dynamic(T,r2[T.source,index,None])[:,0]
    if raw:return g
    return np.stack([g[PERM[next(i for i,G in enumerate(GROUP) if G[j]==0),IN]] for j in range(4)])

def fresh_layers(plan,p):
    R=Transfer(plan,p)
    X=PORT[1,R.source]
    tilt=np.array([float(Fraction(5,6)**k) for k in range(7)])
    R.w=R.w*tilt[counts[X]]
    U=Transfer(plan,p)
    U.w=U.w*tilt[counts[X]+2*((X&6)!=0)]
    return R,U
def sidecolour(plan,p):
    R=Transfer(plan,p)
    full=R.source.copy()
    for lo,hi,n in R.rings:
        r=R.source[lo:hi].reshape(-1,n)
        full[lo:hi]|=r[:,::-1].ravel()
    assert (counts[full]==plan[2]).all()
    tilt=np.array([float(Fraction(5,6)**k) for k in range(5)])
    R.w=R.w*tilt[counts[PORT[1,full]]]
    return R
def adjacent(rows):
    # Ordered pair: each non-opposite side and the next clockwise,
    # followed by each side and the preceding one.
    pairs=[(i,(i+b)%4) for b in (1,3) for i in range(4)]
    return np.stack([rows[PERM[next(k for k,G in enumerate(GROUP)
                                      if G[i]==0 and G[j]==1),IN]] for i,j in pairs])
def allpairs():
    return [(i,j) for i in range(5) for j in range(i+1,5)]
def aggregate(adj,turn):
    n=adj.shape[1]
    result=np.zeros((10,n))
    alt=np.zeros_like(result)
    pairs=allpairs()
    rotate=[3,-1,2,0,4]
    for i in range(4):
        j=(i+1)%4
        value=adj[i]+adj[4+j]
        result[pairs.index(tuple(sorted((1+i,1+j))))]+=value
        a,b=rotate[1+i],rotate[1+j]
        if min(a,b)>=0:
            alt[pairs.index(tuple(sorted((a,b))))]+=value
    result[:,:9]=(1-turn)*result[:,:9]+turn*alt[:,:9]
    flip=[0,4,3,2,1]
    rev=[pairs.index(tuple(sorted((flip[i],flip[j])))) for i,j in pairs]
    result[:,0]=.5*(result[:,0]+result[rev,0])
    return result
def pair_gains(plan,p,q,A,base,turn,reference,inner=None,fresh=False):
    Ahi=Fraction.from_float(float(A.max()))
    assert Ahi>=q and 1-Ahi>=Fraction(3,64)
    for k in range(17):
        limit=max(q,Fraction.from_float(float(A[counts==k].max())))
        assert limit<=Ahi+Fraction(3,128)-Fraction(13,32)*Fraction(5,6)**k
    R=sidecolour(plan,p)
    later=return_value(R,return_plan(R),A,True)
    now=extras(R,p,tail_rows(plan,p,transfer=R)[1],base,True)
    paircost=np.vstack((reference[1:],reference[1:]))
    delta=adjacent(later-now)
    if inner is not None:
        pol,X=inner
        shift=np.stack([adjacent(Y) for Y in X])
        pick=np.array([(pol>>j)&1 for j in range(4)]*2)
        delta=np.maximum(delta-2.**-25,delta+np.where(pick,shift[0],shift[1])-2.**-23)
    else:
        delta-=2.**-25
    v=np.maximum(0.,(13/32)*delta-(3/128)*paircost-2.**-25)
    if fresh:
        G,H=fresh_layers(plan,p)
        ahead=return_value(G,return_plan(G),A,True,H)
        behind=extras(G,p,tail_rows(plan,p,transfer=G)[1],base,True,H)
        bonus=(13/32)*adjacent(ahead-behind)-(3/128)*paircost-2.**-24
        v+=.5*np.maximum(0.,bonus-v)
    log('adjacent',v.min(1),v.max(1))
    return aggregate(v,turn)

def tinted(plan,p,A):
    # Subprobability measure p*(10/11) for open vertices in y=0,
    # 1-p for closed vertices. No renormalisation.
    assert A[0]==0.
    for k in range(17):
        u=Fraction.from_float(float(A[counts==k].max()))
        assert 1-u>=Fraction(9,16)*Fraction(10,11)**k
    T=Transfer(plan,p)
    deg=plan[2]
    allm=T.source.copy()
    for lo,hi,n in T.rings:
        r=T.source[lo:hi].reshape(-1,n)
        allm[lo:hi]|=r[:,::-1].ravel()
    assert (counts[allm]==deg).all()
    tilt=np.array([float(Fraction(10,11)**j) for j in range(5)])
    T.w=T.w*tilt[counts[allm&15]]
    x=A[:,None].copy()
    for _ in range(4): T.apply(x)
    op=connection()
    z=op.initial(p,A)
    z*=tilt[counts[B&15][np.repeat(B,np.diff(op.base))]]
    for _ in range(3):
        for j,(closed,opened,size) in enumerate(op.plans):
            a=p*Fraction(10,11) if j<4 else p
            z=(np.bincount(closed,weights=z*float(1-p),minlength=size)+
               np.bincount(opened,weights=z*float(a),minlength=size))
    y=op.finish(A,z,op.hits)
    return (9/16)*(y-x[:,0])

def tint_columns(plan,p,A,turn,reference,supplement):
    tx=tinted(plan,p,A)
    u=np.zeros_like(reference)
    assert A.max()>=.5
    eta=1.-A.max()
    for j in range(4):
        idx=PERM[next(i for i,G in enumerate(GROUP) if G[j]==0),IN]
        u[j+1]=np.maximum(0.,tx[idx]-eta*reference[0]-2.**-25)
    u[1:]+=supplement
    a=np.zeros_like(u)
    a[[0,2,4],:9]=turn*u[[3,2,4],:9]
    u[:,:9]*=(1.-turn)
    flip=[0,4,3,2,1]
    u[:,0]=.5*(u[:,0]+u[flip,0])
    b=np.zeros_like(u)
    b[:,0]=.5*a[flip,0]
    a[:,0]*=.5
    log('side counts',u.max(1))
    return np.vstack((u,b,a))
def pure_pairs(events,target,k):
    blocks=[]
    for i in [0,2,3]:
        h=3**(4-i)
        ids=np.flatnonzero((np.arange(243)//h)%3==0)
        pure=(events[:,ids]==events[:,ids+h]).all(1)&(k>=1)&(target[:,i]==1)
        blocks.append(target*pure[:,None])
    return np.hstack(blocks)

def zenith(plan,p,q,A,inspect=False):
    # Signed difference for the perpendicular face under last-plane weights.
    T=Transfer(plan,p)
    R=Transfer(plan,p)
    R.w*=np.array([float(Fraction(10,11)**i) for i in range(17)])[plan[2]]
    terminal=A-float(q)
    late=return_value(T,return_plan(T,final=R),terminal,True)
    empty=(PORT[0]==0)
    remain=R.apply(empty[:,None].astype(float))[:,0]
    for _ in range(2):
        remain=T.apply((empty*remain)[:,None])[:,0]
    g=terminal*(B!=0)
    h=terminal*((B&~9)!=0)
    h[[2,4]]=0.
    m=np.stack([g[PORT[0]],h[PORT[0]]],axis=1)
    early=T.apply(remain[:,None]*m).T
    first,other=bank[p,q,1]
    allz=np.stack([first,other])
    result=(9/16)*(allz-early-late[None,:])
    log('last plane',result.min(1),result.max(1),resource.getrusage(0).ru_maxrss)
    if inspect:return result,allz,early,late
    return result
def edge_delta(plan,p,q,A,inspect=False):
    # Signed difference for the perpendicular face under adjacent-face weights.
    T=sidecolour(plan,p)
    terminal=A-float(q)
    late=return_value(T,return_plan(T),terminal,True)
    empty=(PORT[0]==0)
    remain=T.apply(empty[:,None].astype(float))[:,0]
    for _ in range(2):
        remain=T.apply((empty*remain)[:,None])[:,0]
    g=terminal*(B!=0)
    h=terminal*((B&~9)!=0)
    h[[2,4]]=0.
    m=np.stack([g[PORT[0]],h[PORT[0]]],axis=1)
    early=T.apply(remain[:,None]*m).T
    first,other=bank[p,q,2]
    allz=np.stack([first,other])
    result=(allz-early-late[None,:])
    log('near face',result.min(1),result.max(1),resource.getrusage(0).ru_maxrss)
    if inspect:return result,allz,early,late
    return result

def upgrades(plan,p,q,data,weighted,active,complete,prior=None,pair=False,tint=False,pure=False,adj=False,roof=False,edge=False,fresh=False):
    A,_,_,_,_,turn,loss=data
    g=A.copy()
    g[0]=float(q)
    T=Transfer(plan,p)
    if active:
        assert q<=Fraction(2,5) and 25*A[IN].min()>=4 and 25*A.max()<=21
    x=A.copy() if active else g.copy()
    for _ in range(4):
        x=T.apply(x[:,None].copy())[:,0]
    if prior is not None:
        # Unrestricted side contacts. E[1_offer*(label-q)] is the
        # nonclosed probability less q, including the rejections.
        old,rad=prior
        assert pair
        free,restricted=bank[p,q,0]
        policy=data[4]
        v=[]
        for j in range(4):
            idx=PERM[next(i for i,G in enumerate(GROUP) if G[j]==0),IN]
            val=np.where((policy>>j)&1,free[idx],restricted[idx])
            v.append(val-old[j]-2*rad)
        v=np.array(v)
    if roof:
        assert prior is not None and adj and pure
        whole=zenith(plan,p,q,A)
    inner=(policy,edge_delta(plan,p,q,A)) if edge else None
    op=connection()
    def crossing(g):
        if complete:return op.apply(p,g)
        return op.apply(p,op.apply(p,g,2),2)
    xinit=A if active else g
    y=crossing(xinit)
    # Improvement from the stronger side trajectory. Read all four later
    # responses, then compare to the previous label with a late trace.
    base=A-loss
    base[:16]=0.
    if prior is None:
        before=extras(T,p,tail_rows(plan,p)[1],base)
        v=return_value(T,return_plan(T),A)-before
    gain=T.apply(np.maximum(0.,A-float(q))[:,None])[:,0]
    changes=np.maximum(0.,np.vstack(((y-x)[IN],v))-2.**-25)
    log('upgrades',changes.min(axis=1),changes.max(axis=1))
    if tint:
        supplement=0.
        if pure:
            term=(B==0)*float(q)
            late=return_value(T,return_plan(T,term),A)
            known=extras(T,p,tail_rows(plan,p,term)[1],base)
            supplement=np.maximum(0.,late-known-2.**-25)
            log('pure pair extra',supplement.min(1),supplement.max(1))
        extra=tint_columns(plan,p,A,turn,changes,supplement)
        if adj:extra=np.vstack((extra,pair_gains(plan,p,q,A,base,turn,changes,inner,fresh)))
        if roof:
            assert q<=Fraction(2,5) and 1-Fraction.from_float(float(A.max()))>=Fraction(3,16)
            full=1.-g
            sj=return_value(T,return_plan(T,full),A)-extras(T,p,tail_rows(plan,p,full)[1],base)
            minus=full.min()*changes[1:]
            gap=[]
            for j in range(4):
                idx=PERM[next(i for i,G in enumerate(GROUP) if G[j]==0),IN]
                gap.append(np.where((policy>>j)&1,whole[0,idx],whole[1,idx]))
            difference=sj+np.stack(gap)-minus
            log('weighted over plane',difference.min(1),difference.max(1))
    alt=changes[[3,1,2,0,4],:9].copy()
    alt[1]=np.maximum(0.,gain[IN[:9]]-2.**-25)
    changes[:,:9]=(1-turn)*changes[:,:9]+turn*alt
    changes[:,0]=.5*(changes[:,0]+changes[[0,4,3,2,1],0])
    if not weighted:
        return changes
    # Sides are improved before the opposite. Its original closed
    # probability above eta can be used as an extra terminal weight.
    G=1.-g
    price=G-G.min()
    assert price.min()>=0 and price.max()<1
    old=extras(T,p,tail_rows(plan,p,price)[1],base)
    new=return_value(T,return_plan(T,price),A)
    y=np.maximum(0.,new-old-2.**-25)
    log('weighted sides',y.min(axis=1),y.max(axis=1))
    if roof:
        u=np.zeros_like(changes)
        u[1:]=np.maximum(0.,difference-y-2.**-24)
        log('second side gain',u.max(1))
        a=np.zeros_like(u)
        a[[0,2,4],:9]=turn*u[[3,2,4],:9]
        u[:,:9]*=(1.-turn)
        ix=[0,4,3,2,1]
        u[:,0]=.5*(u[:,0]+u[ix,0])
        b=np.zeros_like(u)
        b[:,0]=.5*a[ix,0]
        a[:,0]*=.5
        extra=np.vstack((extra,u,b,a))
    cw=np.zeros_like(changes)
    cw[1:]=y
    # Physical positions of the opposite in the two rotated readings.
    ca=np.zeros_like(cw)
    ca[[0,2,4],:9]=turn*cw[[3,2,4],:9]
    cw[:,:9]*=(1.-turn)
    cb=np.zeros_like(cw)
    flip=[0,4,3,2,1]
    cw[:,0]=.5*(cw[:,0]+cw[flip,0])
    cb[:,0]=.5*ca[flip,0]
    ca[:,0]*=.5
    values=np.vstack((changes,cw,cb,ca))
    if not active:
        return values
    z=(B==0).astype(float)
    nxt=crossing(z)
    for _ in range(4):
        z=T.apply(z[:,None].copy())[:,0]
    rare=np.maximum(0.,z[IN]-nxt[IN]+2.**-25)
    log('opposite activation loss',rare.min(),rare.max())
    cost=np.zeros_like(cw)
    cost[0,:]=rare
    cost[0,:9]*=1.-turn
    cost[3,:9]=rare[:9]*turn
    cost[:,0]=.5*(cost[:,0]+cost[flip,0])
    return np.vstack((values,cost,extra)) if tint else np.vstack((values,cost))

def penalties(events,bound):
    # Maximise .4 times the passive marginal minus .16 times the active
    # marginal over the three endpoint laws for each other exit.
    tab=np.array([[25,0,0],[15,10,0],[4,0,21]],np.int32)
    trials=tab
    for _ in range(3):
        trials=np.kron(trials,tab)
    assert np.all(trials.sum(1)==25**4)
    result=np.empty_like(bound)
    for i in range(5):
        h=3**(4-i)
        ids=np.flatnonzero((np.arange(243)//h)%3==0)
        no=events[:,ids].astype(np.int32)
        m1=events[:,ids+h].astype(np.int32)-no
        m2=events[:,ids+2*h].astype(np.int32)-no
        assert np.all((0<=m1)&(m1<=m2)&(m2<=1))
        # Integer dot products of length 81. Use exact binary64 products/sums.
        z=(10*m1-4*m2).astype(float)@trials.T
        result[:,i]=z.max(1)/25**5
    return np.maximum(0.,result+bound*(4/25)+2.**-44)

def effective(events,data,changes,q):
    # Success with a single active or available exit determines S and V.
    power=3**np.arange(4,-1,-1)
    target=events[:,2*power].astype(np.int32)
    k=target.sum(1)-1
    assert k.min()>=0 and k.max()==4
    eta=1.-max(q,data[0].max())
    ew=np.array([1.,eta,eta*eta,eta*eta*eta,eta*eta*eta*eta])
    reg=target*ew[k,None]
    if len(changes)==5:
        return reg
    rows=target*ew[np.maximum(0,k-1),None]
    combined=np.hstack([reg]+[rows*target[:,j,None] for j in (0,2,3)])
    if len(changes)==20:return combined
    penalties1=np.hstack((combined,-penalties(events,reg)))
    if len(changes)==25:return penalties1
    tinted=np.hstack((penalties1,pure_pairs(events,target,k)*ew[np.maximum(0,k-1),None]/np.maximum(1,k[:,None])))
    if len(changes)==40:return tinted
    merged=np.hstack((tinted,np.stack([rows[:,i]*target[:,j] for i,j in allpairs()],axis=1)))
    if len(changes)==50:return merged
    assert len(changes)==65
    eligible=np.hstack([target*target[:,j,None]*(ew[np.maximum(0,k-1)]*np.where(k==1,1.,.75))[:,None] for j in (0,2,3)])
    return np.hstack((merged,eligible))

def compare(q,data,val,radius,events,changes=None):
    cap=data[0][IN]
    M=np.array([[0,1,-q],[0,0,q],[1,-1,0]])
    change=M
    for i in range(4):
        change=np.kron(change,M)
    rows=events@change
    on=events@np.prod(np.array([1-q,0.,q])[STATES],axis=1)
    off=events@np.prod(np.array([1-q,q,0.])[STATES],axis=1)
    # A priori absolute bound for roundoff in the context computation,
    # including the l1 norm calculation and head adjustment.
    scale=max(1.,val.max(),-val.min())
    err=(np.abs(rows).sum(axis=1)+2.**-22)*radius+2.**-27*scale
    if changes is not None:
        bonuses=effective(events,data,changes,q)
        err+=2.**-36
    margin=surplus=1.
    for j in range(0,len(cap),144):
        a=cap[j:j+144]
        delta=rows@val[:,j:j+len(a)]-np.outer(on,a)-np.outer(off,1-a)
        if changes is not None:
            delta+=bonuses@changes[:,j:j+len(a)]
        assert np.isfinite(delta).all()
        margin=min(margin,delta.min())
        surplus=min(surplus,(delta-err[:,None]).min())
    return float(margin),float(err.max()),float(surplus)

bank={}
def preload():
    # Keep one signed law per terminal function. Only state numbering,
    # adjacency and the two deterministic insertion maps are shared.
    todo=[]
    q=Fraction(32834,65536)
    for density,key in CHAIN:
        p=Fraction(density)
        q=Fraction(math.ceil(q*2**30),2**30)
        if key in SIDE:
            A=decode(key)[0]
            term=A-float(q)
            g=term*(B!=0)
            h=term*((B&~9)!=0)
            h[[2,4]]=0.
            for tone,subset in enumerate((SIDE,ROOF,EDGE)):
                if key in subset:todo.append(((p,q,tone),(g,h)))
        q=p
    assert len(set(i for i,_ in todo))==len(todo)
    for i in range(0,len(todo),3):
        section=todo[i:i+3]
        ps=[k[0] for k,v in section for _ in v]
        tones=[k[2] for k,v in section for _ in v]
        funcs=[x for _,v in section for x in v]
        ans=Cross(perp=(ps,funcs,tones)).values
        for j,(k,_) in enumerate(section):
            bank[k]=ans[2*j:2*j+2]
        log('side batch',i,len(section),resource.getrusage(0).ru_maxrss)

def check():
    assert __debug__ and np.dtype(float).itemsize==8
    preload()
    events=contexts()
    plan=layer_plan()
    log(len(IN),'masks',len(events),'contexts')
    q=Fraction(32834,65536)
    for density,key in CHAIN:
        p=Fraction(density)
        q=Fraction(math.ceil(q*2**30),2**30)
        assert 0<p<q and Fraction(float(q))==q
        if key.isupper(): assert 5*q<=2
        if key in SIGNED:connection.cache_clear()
        witness=decode(key)
        val,rad,(b,e)=evaluate(plan,p,witness,key.isupper(),key.isupper(),key in SIGNED)
        prior=(1.-b-float(q)*(1.-e),rad) if key in SIDE else None
        gain=upgrades(plan,p,q,witness,key in WEIGHTED,key in ACTIVE,key.isupper(),prior,key.isupper(),key in TINT,key in PURE,key in ADJ,key in ROOF,key in EDGE,key in FIRST) if key.isupper() else None
        margin,error,slack=compare(float(q),witness,val,rad,events,gain)
        log(str(q),'->',str(p),key,'radius',float(rad),'margin',margin,
            'max_error',error,'slack',slack,'KiB',resource.getrusage(0).ru_maxrss)
        assert np.isfinite([rad,margin,error,slack]).all() and slack>0 and error>0
        q=p
    assert q==Fraction(DEST)
    print(json.dumps({"interval":["1/5",str(q)]}))



DEST='395819/1000000'
ACTIVE='AJKXS'
WEIGHTED='AJKXS'
SIDE='JKXS'
TINT='XS'
PURE='XS'
ADJ='XS'
ROOF='S'
EDGE='S'
FIRST='S'
SIGNED='S'
RELATIVE={'d': (None, 2, 8), 'c': ('d', 0, 23), 'b': ('d', 2, 8), 'f': ('c', 0, 8), 'A': ('f', 2, 6), 'J': ('A', 2, 5), 'K': ('J', 2, 5), 'X': ('K', 2, 2), 'S': ('X', 2, 2)}
CHAIN=[('30147/65536', 'd'), ('7045/16384', 'd'), ('26837/65536', 'c'), ('13245/32768', 'b'), ('215553671/536870912', 'f'), ('429496729/1073741824', 'f'), ('1241/3125', 'A'), ('39627/100000', 'J'), ('19803/50000', 'K'), ('39591/100000', 'X'), ('395819/1000000', 'S')]
BLOBS={
    'd': (
        b"{Wp48S^xk9=GL@E0stWa761SMbT8$j;D?ke$Xx&dHEPf-1%d{4<eF4klNgHPb9@NUfP6(qr<=@`5r7R1b1>l{R2Y{Nz;55T;RB?jico;%$v0D!u?P{Yz@y#BIBp=}!T9H))ncm7OY4IrGdSwnq3wcM8-6}|cb(-KXyS_W1k`KtO0NTaJY7D$g}OE_vAqiv6T4e-ZegHT!CeV;ALFn4p`E~6qj|2YvDTH%DviJGaBv-`H?_e?KNEuNC{IG;@oYvIa$DuYxA$0SvULqH>RV_*HG3e!t)mN_{~rdU>UF4l*9+lQpWkyo0NTo7@iUpgeKO4d+|>s*T*TyQ$%GTv)Tuj5;Z*0*rA?20RA*?m-pMg9>g1&xK3f$z2nDzPY{-VeNZ92mz;=;vvF1mwcEwf{{$R7i)8gpn0nI`<bApr%x1y(EsWJ9srB3QN+8)Nj8EIO@vIM}8X<RxS7*Uqe_!5&{eNK222P)uiZ3%#K"
        b"&tBJ&V~gvCL+qnQW|dg#<ua2VV9?ZP!gMx8u;BAftV~*u%mZ1cKI&F?so{VU>qQw@@w%v;Sf?Y#n+`s#H5J@6Ek@#7NJ7^J>h=XSDvouwz`jCbVN<@x9+^Dj9<>YVOzw%wZ}<Rfk%MpI?D2yvP7BAV>)!TUOwKz%u)XWJoWnOObw)trvZ127?V$&3YwKHaX4QxxlY$4`)3U9a@4T=OjcrCQ(zv2D7Q4XKKCOPZ@5`|fHi6+9f)h~F`aq4=?$6RwrzfEL^JO_7FElWV{5(t6TI|5<?rR9`j5_#i&7-bscY^3$)5nR<J~^^`^`-UtMP|Gfaa00S{o4j|`tqU-wa-f9edBMB&HBj(1G-10P#pqZC|8B1%2Ypc>uNoP<5Hh45_O)?y5~`}>bh?#1cPK%`9OKcOt3hUgtmg`iS}Rnb&UY@5R-LV`;G(2DAn1f(H-ju#*s@9vZ|(frgEj}aJC4han#~bN^bo!8C7vC"
        b"`o4FHmR@!H7fenV75CTfyi95!I5#47#E04aODiF?8mSMRgh5U1KajN*HJ*2)8NrI6Dvt$k;9zHDZ;~!;o5Y005cA`xDPVyrr}@N^3`<2^dD$gD<-R>2UQW}aIpTj~Ra}A#dFxNX%y$%O!j{!nsy84(_Rq8){78G<X#FO5Tw?S54BgaJK~RBaU#zyEKZF3Q`$d~EI5xd~4ZHXjR<fg4e}E^pGhgOQ3#k$|jqd=XJxLWV(3le==SyXp#QVHz+#Pd3+SWkTljm87b?HD0DuOmt+J~Fq=t2C%Z)zy=+h5ZZbADzBJFE@W?wmnrF)(*tJV>^aCt#t$lQ%beEmIDG*$V&hYy9oAZ>BSrBlI;2L#pZpA2KeA49}pNryL?PeZEl8z&uK91b>v!KuKm+MCHG|q;(q9>#i}_^R@`@4*FOZ_Mc5ISSQH<->;nRhgc+Nux8R10DYGsbdKS6ckM-M2UkLg&g~pt1CZ9$zZ#v9"
        b"V28Z+hhI!*!oO>O{7E1)pV~q$b0t3ufRgz|hqEb9_)1H;{jILO<4vC1yXa1~#nW~z$#KlFCP$n+cHi)CgwxGGV|cD))<v;#gIeen<^JV)6{Jd#dV<4@9jGP3?9e>~a2`g_%?<2imFDY}c7vL?>v@LBA@dMp%oonFRfBTXJh=E<t{2Z@zsry;$EHoCpI1*Y$jT{`{tv3B_G>@PuXru5?u(x`7pc=uE!~dM%=X%9t24$(VD*QaE>2(wZo^is;TDPWP$Yp6Us$eOHP94Oet5m-`89}0obxoZ`Jqq?$A`*aC{dT_QOEIgwsFGeJ-kEy;lx1JVW9aOFT6c;FZ^$~t<tuvb5F$4e;OeBA^|!RVEz1jn)kJWijU-B7k+6gWZ2uaKi1Zv)zwqQS&@6^!ub0vdEt4mC}T^ZPq}0hyt8hVUU{#7?bMtS9>+!a=(9wQU))d72YVvCWk8ddPdeUK7DGSPm@q^s=?;DirUbCa"
        b"Vw`B=p?2;*wz-#6;;B{O-ub#OG<n$N5-4d52OUoi@D8o{jrI#ZdSwn}UHXiLfTaCfc5fWhI@xaqvCafua>)i_k^lBcl8obR{2#RfAqQ(&c%@USP9OoPWE9OLQR`64)nprZXqLwiL_iATODKNPWzMj>=t0u$U&Qdzl^QbhhVc#Wb8&khIh1p2o#ZuOz>vD5P)A|C4<4LEIQZmdO$h0m>-SXPc~54x#Ow%tc%NGD<7})TBL6%uWvz^8C}*O9f6hvprSo`~QsNAnAZQmsM}X6)N!Tq6(!K1BEF3jH9JwH=H#lB`wm{tj0(x6$IU7@fw}tWH5h5g4@y;;1dpj7#R{NI60eg66P=6|WmJNu%H!@6Mk_7W<AN(WL%!dAehh?ig6b%+Rv_X-#z@xOJVIsXkhoEnhIKd$Dw2sYfoP&#~u$j$AVMVmS)H|0`N(Po2O+17B*lTWL)A2acwcDC!lFv0KBGUw}LExC+PCMMo"
        b"hpVf4kqoT=+KZN3^_rzfBjgp;(L9jVFJ~^(N4#VwvalZQ?&Se9<u(OKYhg=Zy5{L_zgnOgIdvJL`Kt>RD$ZY+*>)9GN+X5bcSO=Hc)feH4dNz*hSSHP?ztM0r}s1lAngn(*I01qGWj}6#eRqmrVtxL7%bjBscWIeX}MQNKSG3G*Ae#+ls4!?_eEEY$_5rrKj7O)Hibba>I@r$mf|=JOpX`9coc~pO|cpUKAQkTL>4#IQnOkiV%+T`V(?>-;kbS|Hg>IL3$My9Q4h~^#0Qd@=b{NYgu1c9t6ecFgme@IdviD~9`5?Yz$lB@0`_}i`k*}WQ{$`V%c{xu$C;i+l=_kV7e(6hxQ%FTy}_yVg`@eq?1aL5LObm(wsf2Tby@9n(Y!cWZnQGsOQ4HEk^5bs?)^mifzSoS>PME3b7kN>!c3~xn+or)8(uyXe>&h^F3r$)_Pw*AJj8XN@v|inPxUpf;)CWG?qz}QtMN2k"
        b"8%MY309+L;)v2TuqDjK^w{8gla4(27tPT)m6Y?-ZaVa`;vDE#te*Q({0;k(^GiQ73Vf2RS00VY5dE|DdOb8{6;qVNBQ$<ur@#m0XSJzEq9xP(A7NA%1QPAnYDqyF^bc`D$rcB%!h&np~Z=QE(n&7-km>CqB4$~5Sq@D!QlrLN?b)KS-f5y3#yzdM95=yv0w-~D$Sv7ZjNp{@cl0^BhdfX`OR9D{&xuRhe&G$b=MhF0oYTQ^#MR@EC0Ovp%hq$MOE**IE6DE*}D2DdfT>ec(d6!la3wLOzZ*Rc$xOKiLOPsyyK=aX!6;N#(ttur?h@N7gNv_)m$$x^t+%#|FOqkY?QCqXzTS)PVRiS=PUf2td&DlS;`DT^F;>i`=H^v&#&Sk(N*@=uG6on&To3qd9k{qeC?B#X=g{GT3UcvDXq?K{N8P5yaz<DDJhmv#br6@QbCi|K>TVRHERrlf%m+}XdGh$LuD8s)BoM17R"
        b"D*vGkN-p&VY5K&>1xB_3-u1yyvU1Bs%erk%BE81y*8vhrqne=@AoGYQ3ieVF;U6#r`~^QhB5|GkA75W=2-Aj5+GWzKTl^TnR2H6}*SakH?Qhc1?ec~p;A3{tJUQQPG!7;I9_h~&fwgs>OdC#!XVAZ1(L$j&c{xRg;UPz{c`Aofw560l5<Petq)_CMx~@cC=&dpbS@kDabIkQIj{3%CpqT)kIACM75eNG@oMeH^!+~iK{KSd_UuTm9-|z|xkhp!&((Zwh|7LA23}Qs@$2=t&Vo&AoO1p#34TrKHCtvFv|63}b@ibl{n?8<F54{YMCug=jwvsS(Y@zT-Pvz;jil038bdboS{yks*nXPVd*GSt_Y-k>0!eJ0cnrR-ur9$IQ<_A*OZZj2ii}6!Mg*;gWDgT0q4wPnYL;)<M<AnS$>ChfgOM+m!pdhGkoXkh_p19^fmHw?3pn!+r-+G^aTKUoXfJz)Vq#ej8uVKp{"
        b"k2|1DcVy-rr9DP-zI2@~7)x=_y<+}etwH%}35k)r!ukj}3bLyGk6(L+us<fGqJ|<2<e&dT6N=Pjz=danfZi&H9WuE%21CX+{PbUT#3xld$8Tw|Vz3d5+Ax>-*^8N02lvv&l3tL}^?8X_US{zr4X|Axj29f}f%#??8mr$CN?^;ChP>?2^X#!uAcxk|>@&6<(8K%QONTon3(Dk!>$<FeFBJ>70J}?6$xfr^Q%A`b#OQ4XmW+mqPN8Dx!r!W;=e<-^uz}QjPv05xuVA9_K)66I*<D44o)S_$Fs?eDp<Yi1V8<zdRZ(W(*6tl!Q=Z&|v@-uAQ?ag4hk|sjKE)}1P-sES*lN%^>^ieIY44(CI@OBpeA-_AO#|5`K+#`b>~JtvooWU!atubW5-v9yvRMSA#+ioQB@-Dsq*MXNBR9xu*m!9_33RfJVl1mJYc*4zUBT;twD>l`Z2a(4s?ug#p5Pu3qYD4G8GP(`aYg<M"
        b"p+w3UQ+!P64VkH+EmVBM#qc032_{1Z9r3hbSq+8_MC*k{2gmK%p=7MZsCZyUk15Hj>UrL~60hf2oD0i0ZNPV^X!}@}EsohCzN)xJPt3}aDttapA`p&^41J;zk|Zn&ps24OPZJ%r3e#5zjhY`X>Ngr6wupcXR4S1|8Fu#@$pt=WI)x}q2J7&Z!S6fuQ;I$=td&vt)^6wtW-wT8&=0qF*nRPbV%SBimJ<3iSN=j~pbEjdGHksT$cCAU`g~ZB!&+>J^~_XD*b65~KN0t=iQS19ChGzt8cy$srgHWqHIiE2zax)^aKN^E7W#^T10}o*s(D2Iet{pi>lKRkRCdRJkb}nnqltZ@ar++ig3%&z@RDusM@DBia!7)#>MNqOxQMQHF}&_NL7+Rl&YrQ7Bsw(JdXz50*~0hJPC|c=QP(l8LZ0Tk_FX-2H?~ecp`M_1mxy&)%fg+15vr#SuL_leCFD>?9WzSo7Y%-NHVwuD"
        b"*@4#-V}h-_&l#(~Pd-70_G&xv1!MA1a^0S(8h?1V_&rBMN{n|e>|$oWN=oryHzK!T`8UazbU-k5>D;J2t&gor8d?KIH=v0f#LD<}smMT;94xsdTQ?gEe~gnx#vU!LJmB5r%3Y#QX#JVgB`0$l_3_h`+ol(Qyb@`kYaW>^Mu&=)Dz<9pFtrLV%u+?RF~~U{5hMO6hJ-?Y>y%~~bpl!i;{Q=!B<^;2`-t^I&jh!-tw@wL;L}c9IS)96TR%R)inv@!)0N4GEP*@DIaBIC+`P*G9=PtYIi`_FfIP~9&5VC>1bw<fSBhYK4w4@`GuHc|;n4{G%uP|cJktHiv$Z^UU*f-Cx5h|>55KrTwMhvYwzYcT^`eYdB_}rw$qv7DcMTA}L&<k&sJCm?X8G`2KH+(%ppUGVMuU#%C2KSe28^02Bc1(x?%@TT^sFqaP-l_@10w?w7;h_Hfe~(I8sM2HM4yBFk^$hf95F0v;tpe~"
        b"<k&yl7T=}%(WZr#H*P=`bvyie1B3i)U*4Re_-6F0Ng0;ZRJEdt&^ykhd|XrnQpmthQ71y(KjL%W*OrY4?4p`!2{!js9o2CGz*50BM3e`tLPc}=g%Nyqf_(VsE!!vjP#baK*gNBk5TFXe048CAFy=KP72Zkn6Wy8Ob_fdJDXs-SJ<55Jp_}){xVPO|k@MtEf4H+AvH#H4i!vK}9rhIMDV5HvPO!*b7y}N@bsar&LA0%7Y`R1AH8cP=mU?@FU(4r*eZSXtnYJW?jH~W|p<rQ2srC5|9jYetcR^$*i>C$RZI3@6gYI6qF7SLp)j!a&B*)o6n0fV2{U(OF)v1z2<8+(iv14_VpVbm*%8Wn6#+V@^U6kY1LPD3{Z;sQOjX)`3@-?~$FCmbD-H7?K7~|dGAerOFa`6NGrp%iT-QntG`?ocp{-@#VGv%GMcY&ine2|ITPYu|DgI!W(8sxmjiK;t^Tkq5=GlziA<DtZ7"
        b"ed>MbPPk3(Vu3u&^{z&)*Z(D*&JJ^pQizF{G&bS8_Jst34V|zN8x8aFWBnluxr}Cd^Bqz?r~I-w-O%J{7$fU3*Hz)p_yn%}nuo1_2_=}7X!hO42{gg0*Z=Z<MR|1^)IK|w3;})FW%xeo{*KtB&>6ok8eiGm9m)jR1mthJVLmF=XA4L)W_O1cciJH*UZ!@(1l0Pn!h29FN6|TjP|C>QO%r&tWTviN&j(SpP^h!b2R0ib=fYquAAijbSM5W>Bi#cT)ruAmo2cdOIaO|nZF601rFDD!A$A-t;mzSn$N=ctb2)i&NHw`J+u!;3jPlwYqt?upH^7~QNlKu8QF8BTRIYkjsUffLrK+ygBaW7Y*(3s>S-e18KD`vfTf!NDLz!V9vcr&1B4)`F2nwMeLw=EcEQnQQqT>5Sjq}`#jp&3b@#hxVje{W&Qhxk;&L;h%HTN-L*!vK8Wt{Kfh3fac@;MW1uVOUT;!V2IJCf4s"
        b"dla)?e=xqwu}mL}NMxuG{*wLtZ5SI5*`ljkcSbHu8to9<;2esK+dQ$XKXHB3YZ9qwHrh`$4AzkYF(oZX!FfBO&_F;wQ|w+C%+Vyja7Jy~UK5&i!W>O8i67Q2o-OV}`c^HnS)A+5o2C(xB|POLIn5#O&pX_S>5VraBtIj0u>-W}S{QY@TdL4OebSw%&$_`2A_*!3pUpRV|FZqCHEaT;K0pBBA4EriG9#3w>CdWGKAQ^XfI3eKi6KJ}vCDd=MQz$f$72FZi{Zby1TEAf*S5;<h_*V9QCh*XO(y_Bt<`?1=4}hCn^Pk?ljB+_0xg()G*iYsN+J~}Zw8Bd=uFhj_cor7Dxw%=)-qf4=%y}}M1}7B0x7>+1wGdS6n3rQkaq7Sf|v9&R!tc2{A<)Bs?MF~<a&=>fr7)0xex26RW{+RkP)M_EG|tA`FiD-#shXx9N|4n@$LC`%}ex$1D)%X?C}TGG#I=nExJ1n374*4"
        b"pG+P99uDIbSP|~O(=4jBJ)|;^_RJ&0TSWmA#cMl<M&P?X+fq>|`5SZZQ_|pcw*$Xp=z76I(?%I`0Ey<Jqi;dgV<gT`FO^QmJ^ECYrt$Av$wL8;IM7sd#XTR#tw~i>`Pqru9|j{BHsqpWl6xcbKTuLXL1v23)mjx0dTS(TNrwLzg35OqooJYlU;49hdRn2hmiK=w_Hgo7x1Nk6wZ{X*nvD^=ZH7@f^u5Qf&%RD(2oy%{08{{lFHYZ+&b^hE=OH4$qR_<)6(%GMvNcX7RETMP+|7A)ZaN0CUC-p}oh`Wmqyl61&!2(g7rL+{bLtm9b%NpI)`umf+3pLE_#go+|44o*vwDC=so}tTW4c9IEQYHwD?;_dGjo+KKCwY_+~T1Az;rDy=R)xd@Lc%7%+sB@h+;T+CiP45bUWph;<MMwmL6<14c*xkqoqb+WxS^ne2F=iavye*K`Qg8NiUJi6LQh^UC+F`y(NRV&b9=}"
        b"7Nnp1(9>?-YlYck@6=Jq_mn^WR*|HJ#~B*@hlE>(KH)`ofw?$$WB|{vuKZxA$rnKGbMXL<>lo)Vf~yTsehMf5klOk^YV*->*DrX>Ds-{WIHO5lMA>b1n}9Tu-6+CbAj5t6WvcZUTxQ!!o8-?lR^b4;OMu}%z}cR1zQ6oo7yS_btAS)Bil@^dISOgJ@xsSI@D0#~mls`j@bmz^y>a!TUPmzi-CkQc7>YXBsCE~Hn#aQJ6_X9$H5~z$i^qoG1Jc|CZpFrIi<(9Ee^i=6Bos%cg?WT>6C6AnMG$Fr`41E~59vzGJb0Wku9w+Fo5`E|i*oLqV?uab#$svE6go8h*O5wK-+9qQn~@uj{z_MCF*k{97EEKUSsR+vCBnC#%6Qgaa-klqv$UsIOvM{<7hLv0c%bdC`vS<xyA_V(W|c4O^#Ezm?s^AYMf;XlCAU)K6k=P9wlbvQ_(xR3dPp6&VEVu?<y)Qdi?Sy$c&;2x"
        b"PFwpNgjw~`)~H!=f(#6Z@X`AmSi7V`Ebq|n0$Z-j62JFra*^Z+I#S<FQ{?&XBSF($HVFBRvQIhjlxp_K>Bx7Nu7k!r+8|?0b=k7K-xP1~mlHO!8dkg6L!v$WnCXa&(DoE}tmjo<s*Uoq$BFK|r<4bce?`!^4cP?kvOkgoi~6cX*nGlUZMp}q@`yZPvr;gv8vs)EAgdSEeYSPcGxU0KB4Qtm{iaV(20=Gjhg<NXG)c^_gi6pBr<YOL6jpDy*sD>A*-6#BXX-zqxV#ZewP)Tv@r#B0GjI>LT>ASdW;5khB8N{B*Z7g60^K|gGy=?YRMceRdKR$Gvx8{o>Z825EKE+|XQK2D+h-2<AN{t4<3`l4g1VHfm{-uzIf(cx+>mh~e)-_#hF0|Q2a<N7-hGDrTb<IP>{ZU^_FN!;`xV4XcMoT9kKG4@^STzwu!T;zrLPT=zO5=#G^i6*zpo^RtU~GNrs&F^FIJ=Q^#J7>"
        b"jM-^eAgpOPngB|Q{CCoZT~)lFSXP(Zv{6|C2r$;(&~Vbyx>-hyp6K+nH!}9AnHxZ)Vnz>lE1>B8rQOWO-^0$V5Z?<dKc)V}^VJVxDvUE5m|SN#rRmdmw)57tqb!Q=?){Z2ePL+DVl5P+nzT_bS0dKUQN{g|!CLY?l$g3xDW?zmA4wO@q#{a?==?%<><Q#Zyy5g{&lQUInyT391xfhu_R2Igr?F0&feB~wC6kV+fKP)PgEaP8uek9^BLdqcL@*KEo*4n1l$CvrB1dF5$Q7eUz^Jz?HSKLv?(73Ev0)!ta-xynKd{nz#i>_Cq|#cnas}?D)X-Z~T5%+f%bJ4E&Ena+EViM*cgVQq_vGDlUhE!UeP6J)yYxUwq{-+K+t}e|$H9jJyk$B>D4TZZ;d`16>&CQ`>Az|lXTmyX@yko_+ekS(tJvB@$wyuBMzkp<GK4Hv>LRF@EGX$PY)A&Sm>Bmc=i)Z&jAcYJ)_n}c"
        b"H<2{?BIu=O3}UtIl2Ap0<Ss5UJdBKPm<o2Q#~T&Bccs`SZ*g=faE6kHDxFz-6K?zi$gQf9<|v_nslfsMnOTP{+B)|W4_)ya_<kyWE9u_U-fR3YgG@kYC|vS3Sx<wfhq|13(YZdwiIFp+*a}iWf-L3{Mn}WGGtk!?_2~EIdcZX6iVb(jNx@<C_MvAY<GtfT_@O_(A|#Rckr`<mS2x%1<J|aGOc;B*@^GS)oxF>0b8!5*rc}b@F5-C|(cOZIZE8pe*ztShrl)l(3a+eM^q4!rM|(*tmk1){s&6%Y@x};J>wFWV?Of_lE;kX#k_8M&v1~OW`D)-Z7V|nw>|&w`05CS*BY?704S_TEnj`Ez1l5jm$VkQw8v0Y?fw0(tA*=LP^ca1e4&!bJRcTHoC0^p>F=R6uzlQf)1E!xDw6*F_&vHe}(V(>?v*Xr8FW_LDWfzYWyQY{Q5R~<il{*yO=Hq8k94h-QM;JLl9q&(C"
        b"?Xz`XOPu}?*V6@Iw3suVFIaNPHeZ1NV*m|;oc_|dfA#J+SDUn0nl0iq2PoDW6U+HyH7zfeL-<WfIgL;VR~vA_@4LMe@(3aBWof#ipazFe{0GsL>o{IDb|3+!2Tp}kF$1rpljna?m(ZqLzv4=hTn&NUQ>Y}3Vui$^?7Dasb=~Jn!PL<%aj{=V)+m{o19#aA=?M>an4B`;Vf`&0Z2{(YlCPWnBBeH;WxoKL^1phSZTzz;!2Ii_UOSTiM9SRh$)ZCcsbgoLZth}=`GWNJ%{u)67$U=&2fni$LTLtY1##6<2@$S=C!gf{+Hr|bKV+uoyM#phd?=q9oSD|9$vA(8KSX_K`0v6NIZe7gr%6<if<q0iy5}uoo(G^8EE+knLEnw2hY~Dznitf=RmGCfY--|klz&EYoDDV2t}>j%zIyrs;$$rvV*aE;3YjK?eHC~?xa<1Gp<?Tu(M{8az7~tI)}rM-p+~0Nbc;-!T0)()"
        b"eMeOCcoEW_%qm0n&4zlng_4Eznr@&PFn)HE?5`^&T|4&bM^*t8fm4K!jPi_r4Vs4HhqfD!6*P>!+hkuW<M&n>eojZL-_j>4VNRqG=vxHeU$Q`vr5?M*;y3Fe=UG^Q<Ya7$*l=lBW8J=B%8R-y((Zd~`^u>Dt#g`J>HKu@&k8ca)NDtav{ud)0%wq6A&AiAA6(ex_tJIO%}3wlMo6yELy@+Bcm&zC#v2e@9`Fx;QhNA#+y>UIaK=C|%Sq?o1w#_o5~IUVq<}j6$J(gKE!&ACa?xH-xSQ3PhSpl5l)opeg51Pl3LMdZNUIBcj#R$gi<9azPi1ko;QG-ES`ohdu@^9B>nanC5j)p+n1*B-X0-^t_iZn+clpnKR+G?s-s^rMyJA708G@S^Ylu0mTv#WouKB*j(A<i#C0g0Er!knnI>GTtbUQ~cfK0=^*>&*gzQTas?b#)NLo~8YTGoQU2Fpi$t%v4pZy-_@$LmR_"
        b"!@kP@oy>r7jVLd>R@EMQJJ2LICdBp_n64ZLEBS&bnI~?=C~Y<KSAi?1q-@aHN~_(@l4^MAB{j6w&i8bF-M=l56hs!YD^heVoiTVxV-MG?9I=a`&u=>HbOl`uT|e~aMdY>fRl~+gSn>26AUY<ms>PM)=r5=24+G)nWw@@gGM!9$J1J|HxdZ82lmnyVK0$2DeU-D8l~eGKDqR+zu?wZudI(?>6&N%xW^5x}bZsyn!rN_HB8T%S#qqt&prSc#D~Fo9$;ct-GVLP+0YvF)XYU9PBHJ*F1y;B+soq&o=nH7@(Zj`;(v3Rw)G3@W;bGElrZS7pM9@mnV~o?*m^DE-*5gw?q-Tz&%a(m(w!iK!e1|+Yf?M+1(r`|$b{6W}m*|RmYtYot04!fr^pmJlQcHalVRDHStppBF<nz6BXaZU!#|l4bz2z8+S-cge2B227BfV29WBTv|SUdXDS^qVp?qw6$?C_QwL-vN>WZv~2"
        b"RuUJa`vPBxU`MR{NjN$l(bt_JLi}NSru#<A9u~_C_n00I!Ay3+5_`N%eMG~K9xcv%AMOmnO0W?3ON&0@-T`~eZS6uIZ&zLc8B>h>+tP>^Im9gA;bX4a{*pxrT5Mk+70pciEbya`vK}T2ma`{FLE)FOv0Y43Oa7XK7Xa+NKzOS(zUWAxuXmiq8`uM4n`F#X;|tDv6oQsm;aO@8;T&HMMbV`oB1E_yAc)m*9hcvAnZO^e<vQjEk@3USobCNzbY<vgX46DHKi~DI>jcePQpoOye)vWl{qnGceNRbWG*El$nhZ#~iQdYxwlSYrwXz5#X|Jg*4c{J85i5K6Ev<s+d#yfFcoRh)2kDUEo|;h8ea7Wf`i2B?#&QU+<+9jfI)n{;|AfE@B~|SbUCtbI;1CY^1j7e;yHHw6`YrfFvsSEkLYCX6SXsSN`Xzv9)l%;rs)pb+(N^Zz&6P(Ap1Gp37*OPuM4Gaq#75bppvS-j"
        b"HC%FMm2zyT#h1JTo`sg*c04&S_W&T=pKqOQFUO&DG1i|hMK^{<L-)k0IX|{chFncNt@RA<es}ivr+BI+YYt5Zp%i_O+gP8a<k=AkKibCDSa?qs0fhsui?C=nOSBH%vc1Dft*%`;De_ZhdEILQQyj6D^w2ws&uoq?jhoP9hB_)_nXUp#QA*=I1OS<XA;Xl|uRe*rX$_!!C&{#C$)=st$Q@dxsazuirFzCfeB8KOyl~i_MaHa|lt(8F;vpo3!wd@rt^EBz;W_MkuZrV6BQ@%uREnc7xe->p=^ul5_*d?hx=z@6!LW=Oc*9wvluNI<T}<Zc8O%CIn54${DU7DIHb8RQ`kItcITKAWjCCz9gHK4Q{PSK8MH(e>O8fp#`+DTDED<XD`$Age%yQ+Od8TL1aysXDh%^4t89*VY_cA%}UVh&zbZzyjB+FOJ`-#1chII|n43AP;K^aO^DF=FSc9A}PmN6Y?)+mJwII!4@"
        b"5m93nCK!VxdAa*N3^)fID3AB*NjZ7w@0NU>ojgGs(>0Ip0sM#@aN<qsI|SviB|+0CKp&dd(5B#Ua^ANcG4+k@@w=>AZw-1s&Ze&F9I>kBfYKO-16LK<mxuk^^jG1e_6FHol^Bw79*>|Pj%rt5%M7SGSsinw5Us?gke6S@tX-|F=KyoyF@W1nYc`+idh&)^OqW*gkv^4Kz7G|nV&Y@s{ZGd3V!XPnpbDg3|BNrqs6DI5?N4bXI-j$GH)EVlObIo%$NG+wCNebhoQwn3!bIBBRdDjwl#H;&e=L;NM|Yd`Y*N2faj-P{&tW=sEzcx#l`I6r4hngQH25TY&^PSmBAq{A81HuYvM{l6*0QArhGp>1_75f?QYZ$SxYg!D)qdxlUX+vfT@f_~k<)+B8545qY@OyG0%FcqbQE%Lmd?x%CIoyXy>F3t!^{}LU)!aOd@GXN3rsGAkV5^t*(pxizDBB!E$|MLRrF%Q3%Ydd"
        b"65&y6&87zTWOCqN_SlU9{lY7FrJ760|50}_B~@OevG}xKsf^%|O5IcLoxAAeVA03DNjRttvS-WP>3m=gzq3?{-hWl)B{qK;z_<&TVZ2Mk&orp+`607h1;-$S$B8>QrX&kEDZJ#PS$8Hdl%y`a4hIA&4MM>FYS<Bda@;H7_#F!*?u!E9>Dqm`lSR9L??<c=t?7g{t)kd26(|pMJq|j{JHbe%;L_+60#)~Km^~Iwnvgpv{?*dev3lW?M*neUFjyM19Bk2-JS%{rGUC}-e{Z=0J(+3JSLCUPb3~!<=eF6|pEI||LWw0r`_p1ebiXWf6FTZUJo2-49B@2e*UJO>W|rN9Tr;9(#Ra>Zhen0%(Z!sso7>#B<@Qv+j@@&4I?KgtjF7_lYWLnZy+Jg1WQ{a24rN%o(nKw3;3559Nk;pD<4%&Y=X-cPz~0XKM#rogg|q)+Dt<q^Ai#OIubTnCfTt-8sUKsm5jN<o$J~yb"
        b"E?IR_Y}Y6@OP<>00tEN&xbI{4@MVF_ra8cC6LTod8PP)QlK!aDDaN{1hxfiL8yPPD6?je#ddxj3NC_&!flHNcn6XT(?~#~^Jq^`)Q!jyCZVA$jzbZ1II1UMnr)@fl-A8uMJdpB0StyL$b21=tRE~Q&9kQQd+$oDw@~AXBhZ?eM7#@syeSYUHnaS;!wJyy;vV?ZBLHUbv==%c%@Hc&^xqS#F#~w`xcK!oMzBxWAo_^JRUwO?n5J<B@q+ADUEJL7j#mozcXDk-ZpPKlOCKV+JaMJ@Rol6vKMUvM}@y1Y_?45|;RB2~t>sso-{aJhKVT+3cY#V^I3t0Rpf6|*0^1%o3g&R8=R;*xHTqBwhNEgo$sg<#i6z=d?kis5n;dw<gJ~j_A0X=00kN2|9f$;1IpBTit>1^`tFe&dDoPG7cB3|$3cPjePLKHk1_-%8D8*u|ygQwAgfisSuFI0qt>&MASiPdcdz-IT900~#S"
        b"e<OCp_-8d>s7@~^ysnQ?(lYev-0pUd@EjZ!a3Pn*(X39BQw9Bz8^1|AzL+<OP(5UCED7n(YBM0~8zmw$3JZkZhCP>_TMxuxt9{Vq`8QLY&XCZjwjp4;FPK%&({b%_aq8~M))E#I5Cd_+x01EurnjJPA<%~en~a>xDk<<Nu+NPtLh4H8(^5<F+w9Yr!nr5x6fK2GINQOCnCq>tsyTFVy1i`@c{ly1>G0C;ohUk=e5&#(3>oA<$f&U^z6^|0FxqC<YUy@Lg_oV+2+=P~ls%MKf(p~TewYoHTH`*mw)@<{q`D)swL~x<I-o&;>My@Tw0QGt8Kc3Y(7J%lbcZmrdF48co!qw@MG8)3yS__v{5I3>S8xm=mEs=-Yuft+=q*o&^mOcwM|Y;_5-qAAAvlHfVNN`{WK^iKi&^Lyz&(K=bMB*DnEoYufjvSQb0M{2K;ihxI2CkLa<?^R&_9Dvu9#q<t{3xweG0Gql&tux"
        b"sxD+A!wFU@5v1LE?W@3k1B&@ru@l5c<IUBLyK=W8mINFOZEH|eW9w!`RrI>mA}uMLmyTq*=)wM?e|Ggs*=E5mcL>6eXZz%9MmD1`5QdThk1nN&L_2FTw2IFX-*Mb#?BvVecv=ykp*pnimyJ4lCB&P`kjU06E2Q?i3BPpot8tC!p!9|Pi4qTZsdLB!tvhm?nbg7fo%GbaMf}2bfhh6IviKhfX_+#9-|>Db)GCv8>t;Ih{~F|cu8zVl$-wMZoPypQ1o;WMvfyRYvd1~d8+z<ra!h)aiFl9s5jB1zf25W^jk8j_WETJo<xW~r`BZdGKdhO3+k+i?sSCDEV#{R;C%em7-mU145yV^d8%0wY1j(@&IYk%~I6m#*7(Lye`(F4^-WirDi~;Fey@u9TMA^5jS|7Lm@6+E`*1Cc)L<uyXni}v1N>cI!@nw;I$6RlJ%L0e$7_(k%atcO|wcm4UGvVu@G#0;bfEei)9p{9Z"
        b"s)Fx@botR@P`frrnMD;XkG5FuWTXX+R~d7C>a=*l2dsVckDv(C@7$I*CW_&$yRX*6UK}p1?tx-!4-2kscm|am$h$`mbh(9TM{+IHtP4yA+qlGHm``<~3h+Tl`By6NxR?L{+D!rr33)=F00HDzm5%}dJF#+>vBYQl0ssI200dcD"
    ),
    'c': (
        b"{Wp48S^xk9=GL@E0stWa761SMbT8$j;EVJH^IZS}06Rn**gHN8TX0#>k_m3vBCbm}sP>&z*)mzP>I<vah!r6bt`53^EsA4B1FZNfaiSAXFQlUpI`IxvGG5@mYL0kgYlA`<7frp>hY>yWrIST=(*9gOc1wCm6i8#e6kAs|uNW89^*z&O#g|0km|ZLhR8`l(Bv{$KBxPT;V9p;hqvg8|)-V#lbKFA5Lzg!kU%)Y?x&(n{SGbjQ+xB?w28~2%Y-r)e;(w-UQEB%KhUN`HgqAK_>*%H(9l!z$W0Ki9lDUWXk<d0no#l!SxuQZ%*aJo@(jEPprO=q0%!ID*RUvov^g)(}Y3``2Tgr7*wDRu4!*Jr&QshiVd>byR0RL7`47a4&KglhCaS-wgh&{;CJ@^2O({aRtn+pX@2h>h_(mLvDpmpPy`2g4rM!wzUR2F2=`+m;y<ASv9D|F|helz|@2zM&eUW3M&r2k;W>E5*R"
        b"%Z~~Bk`!R@s-4v~%(AI$&Vu7|I9Z3BX7cu1%uEwX&R-V-G%RJ0mLY*t^Nv0i&j!g2KZXV^eV9PmXi;%iNAIf_VD+_(W%ZtOfV>UNffMa89CwixNObSb<LCl6A?rx~h-WsUzRHIKGvdjtp8E&IxAl?E?n7h>Zzr2<qT$FpdgL3H5I3h3dt;+9Anz2Z02oj=ztY^^{59&|U#U}t7mW^MBZr2AJ#TOls$t9xLeiE0e|{-*Q_(VtuKYG&GFFt~t}k4H-ss{kLtr1*)?Nj=dwVAA-KAJh3yaPDb=@6DkPB|5y}^>Gc2V3IeD7(sHs9e~kh$=0cO|p%FHkH$&R}1e27fjeJOlB61~Z`rMzOl6y<b!~3rt8D?M!unnqwI>6?A+G8;0gT{RPCd&!>TVqPXxuzJ22>r$BQ1hSp+tPYdvPtrp=Xs<BcnaOqL|N&7vHnC7eaG3<S60pU4pR13zhH1PC|DR<ufwC?sU_XG|H"
        b"k)Cz^Na;J+#>E5iSS5uzoQEVG{=rW(G4Ekm7kpHVa_NxM_B91n_0%PJzJBfDswjgQ-)2)#uWrtR`z~!mpbeq*hwYAHLGp2bQ{vP{_D4|as+L(oOJy9$jjPpexi&aB7bFi2NV_z2_Tc{7FLeo7Bxeym3L;wU5n+x$YmiuYCBl#lEQ8O2X+Nfz;)=fNg)NkS<6ODYXv^xsuCv{o3o&f(r3=XsN*M{L)}lJ)!+Xo1G91{kB%0PBuEn0gGLscE<#j#TE;OQ|93J0&g-d|GJ5K^E)-nrKXg>re`;jN6mEMe$_E~>a*?sim)*oUXk@~VyJ{9gWJlwd5ocOlZ8#P4p``FCz!ZfIO*tU$ghXd@2d`Jzw0b&Uesm@d}$!0)&_gC-W8ULA-A5OA^o3o82Gv_%aq}oP1m&u_u_x>!<i`{;FWo!nishV)(4u{vTgyNfM<ps$8vVkbh<!iQ#mJ&h6aw`T_`sfl02$K^iIv#F*"
        b"r?HDuKndsfW04;VPCz70-+Q7N;xl#|cBUtsaItKa!-dzO5ny_63FE!+c2#%CYIXF|V5G&j+Xn}?_L44Bv&@~g;$`Tg48*<&A1~K$JEG<3aC9k|?G$Y$%IrZ$pfX+LFBV`6s)y0qE9xR5e(Ujz0dH5T^5MkIU%_bmOX!3!V$miQbSrwFgM5^0MeFgBcOg;Y8DXQsTdusSM)-zJ7vAI%*{?nK&8$b|p8kE3;xBVRPbHCEE;!3ya^>ueuIng7Z=)sD*ZuDoswlhQl*Bu6fG6@WQdP+gt7-|J@a)V;K3_(HfdmxVYWM_xu2ogrBzd)E&>B(^%Ms#y=2segEjD)tJwxFN!@z^B2i9_wlke3JO}CmVZ7d3-PEn0SyOBD;#7!hS`i%Wxr8r7lphr`;=n>hCuI^&4p&EdVt<WJClHZ{=#n~w7LOWD;j5>O&`Nj?fxd!>p97x6?7x+2Ohu-%hfK1N#<oc&p98`7_nmI7Z"
        b"nqNAX3Fah!M=29*LMsc+00000@`T?a)`4br00EB-^_Kzwv$c_uvBYQl0ssI200dcD"
    ),
    'b': (
        b"{Wp48S^xk9=GL@E0stWa761SMbT8$j;EVJhsa*g98q)b|he+0`(0TZ%s?}wCxr#dB#?;bwAylhP{pFr|sun2p^({p0+F}!~s;*6TRLH&)5iCCG-zVvXuOZnw;qtV-SBxeu`&~0fe!z~*7CN>z!b_@~@Ge%Zlg8Nw8~98n=pv*h4aglzX(JLY`kaI%yLXs?iVgjelZO@1G7(%cDMhW!CEsL!KQNLkya+)GLXQ<Qh>isN{RgYb@YWy-cwMo%9(HR@QMO+0E&y>bxaV>STf!#S4b=rJKYg>0RW{rB2?MY0V!MRX=UJK*3}=^<I0);tRzHJ6bk6=!ebw#lDQh41%&s}xtzN}H(bAkyUjj_xtymErT*<tZ&rIa{!`$&W?#LPpOUg;=8{2t0nd%E^-X3Q@aACcw!&K?;*Iar*6+I~;6O^2hDCwXUqY$LOWOm^Vgzeb|T<d$wr18UDd*e6ueB*c93NCMBK}2Xh0svS~"
        b"Mq2a4x}Qb>TO`Rty@&+oGVnrcCY|bL)I#Q!F?$q_7VKj=K==n-gao3h-TbmMC9Md`t-6al(;v3ZPcM}678O35sOCv<@E9_wh#dt=1acW7B!=B)OU2Tz_mY60?}M-|EMCDFJ4Oeb#6{Gy6`HEjRMSES%aX`BGFjJuap?r`Yl<p)1_DUiRlPe{sgB!viRH+uD)tC)*^gyVv3n<&Ela4@aYz5(3VNpJ84w^#Mn)H*KPf7rh<gAQ1kDEU{6v#I0P<L?&trCI+%A0?QfO!aV8e{3p%NzthFwh!2go1j_T7}Gc>-N4D$?lu&M*^O2WpZFIvzCdfy)=snQCW%J@3f#qz9X$Z1f!+?x*Cyaq+P$FkKs13&2r_riFSz*ATt$Tym9DJF$I&0ffD&4(?gRRE3SJrN*lwto6XHkONWgcU_mMrhfj50S{j2H@T6jyU|a+q6<laE3!1?<Q3g_hT#qEI%F$GTsx}lh<)0Pgp$W{"
        b"_(Mzw3XQ`kJFvOtz4~c)?3a-B+dE06U0-<_`@&aF0h?V0M{M0_`N?$qxNdNzCBAdl?liVXU4ysIPSq08*yeAFtmy=IqWkhwPZy>o@kgikA>xM|wS2wlJ)OSXN?w?v@=&WuW=LJ2mW{b?yFz$d)Ya?UDga-9LA5d{bfbb%pPg*g+r+9qOJquNeATA-1Y#b=^&^inH7mEn!d!?7?BBSjDh^#DlSZHcYGpW5q!((FT7Y-Yj%KV|i>2p&m<`2@i4BL!I6>9rGgkNG>$$RNqcg&ZG?%bNUJ2R_Jq>mh9Hd%|->1g+ujo;qUNYqWU(Mg@<&vzyr9sG!5>g~LjSp9epQ_xiQZIp-sulr8G~5h@gl`OKiY%dLz%dHUV6;7&6(R>%AHxngPRF9(NncKvmY)gQ4Xmu%1cXIr6dQ$nHPcyd3hgKtC7exW-X4o&rat1=lCWrTFBqcALBjq$*JLdU^KmL}5R;pIN-k4fxTb^z"
        b"hlJ+ksR@JD640zeEQH(TY8iXxW*+^jT(MBI{jZrux=M;Cb%5k4J{*VFI)45hsyR`T^P8v94uC446`<cXKlIQD9N}LAL5R;LNmwT-(dz&olyUOQP~#4f=VhN{78_D<ziE_URRN-&iXQu?Udh|0%z?FS@#x4X4u#j6P6VpLg9tvh)4zL&mH8zI5=DheV`NArsCRaHFC^}Xe+Gw6*;&pF2LzbuWyjMg`+*Wf*#}eCtzZ!n0NJn5yJ{L$OwyJG-I#X~WL)aN^5eZN%O3qx2bLRz8!4hAM&XlgKXtxew#sDyAp+nwRq|N`(p0{$%bu|c$mF5e4+O;KYk9Yj?r_t5*S*ST#Ymu>+ywg|mi&E*Kx*AU!Cd^RSyfTwIeoJ$TRuZ3&p^InCyEOWD|w7s+=xqZ69rBn9?dL-BnQd4o0$4dVofOCWR<SJ%Y*`o1Ufq8xsmlI-&_i|Ra|OtF+vk$2Ak+m_pR+x{T<tPyza>n"
        b"p`yixDYYJ^x%#L46z*m=0*y$fcdIiAMwDuF{*NF}Fj{tGnx^_xF^7s5IB{D(#*ePD8fl3&^n;Uhmxt8|mKS%%%j&GZH4agj$0Fkl5%>j=X4~<{G@8NC`KH?}L<fxd!!y59>QL3_P&CI;qFGHd=o8)_i$>OBr45xHnTK_$oPz^1tCOFo?=2Oi{zy^$2l=w1sj*q93B4tu+7u58=L$<>?{V<I&;stF>@HkPhD8Omi{)h+fuRM|&u;zZ_FmA;2`X^1jIO#0@Tw9S-`jT(VNvqTskiM#mjj}F{_prx1o$c^eg|(N$+Dp<(nEV&&a|RTg_MEu(RbG70-0cV2M#3vKMKefYvA~m7OW`XYkK)4A7A+0Xr9bcZz1sQ(ZZtg!<T?gfr4fTD;1JWFRKJa`GZR^nWp8KYZ$Eg5(F4)GX`9b2J0B`mF8Cv_VU+1Td>m5Q$><}id>D?8(=zl&gG#+$7(Q4lSz(g_Y%H&Q;nIu"
        b"fLoa)9~Em%Lzku4QG6rvOkG^3^Zue2%v;>N^(KrJPjNFJL^Rn_0p9#U%|=3iMjp&H>kKOkC@MYfo%Nw<=*{G$WcPLUV0?ll8@<xh!ahC{tIy@Y{p*Q3fOHD+x<d|Ie;FJ$%eMPyY#zJK5pc`WwE+yAmmnxLQZyoI;0N7|r*76d(#OYrVZ>9ttnpQ7r2c;=g=w~_81rxVgZJ&bO^qpZkCs&R>R|-XP%XW>lA)ieUaXz6ayyPAxYC>5w}!6tnB{s$;+ZiREZZQ}7wLi9fpF_9qEsTWUJ++@1l!rSFJ5<@$nR;Bv)mcX-yFP1sG_xA(ffCgjWjEaFlkK)o;@U;0s5y!iHFNOzBh4niX=W{=z3Fx+5`2AjkMcz%|b<rC#ZFkf`CeYq4Zm-eNLhq{ga5KR6OgO2<q`x%5S7gS^M~xa$Qw-0+o-SMdjf3)-KKN-cnR9B71*9=rHe7e!K}nGg~UYRXU09(ft_xNkk8q"
        b"BI_Iit3SkzSl}M1ztyVreO!*0rvnPIp)1pToYD+uyBKjJR=J<cW(h-Qi0Rg^y1^C*(NlL#Uy-9?=@C)ltLd;J;+`UUTFlx)6e~6l%WmA>8ke`(@K;P#z!A3~f%?#jZ@9ueWM3OA_md48505TduQFOkA#P)Gtd~{BQJ?D>#Kh({<g5TQ6a3Me)!%+KqLMnU@`gF^a3)|_`6dAW5#{xmve*yz;@~e2SVr^w1)@^zc)KWvBsH6Hq5vz*E#x|*f)H*M*C>a;6`=GaV^`a}zM-s3`cXa`BTC+5`#Ki$eF4ppG-jz2mO35td16u|H18+w6UtJaPtss^Qs6Q6k013(LjO_6JIu<mJ#*OHwY%ZjB*hdb-y!nhA7KV>5UGlU)5~bCD(nwO!;yBor4?jj1=ZTusK$6-8BeNSFCP7o4*>&N@UWzAYl<aXqTU}14GU*FBvHu716fOJ4SKZD^Sw`iESmgHdZ^2i6f5XPM2Uw*"
        b"fKxcSQGY8R@TbGTsKbLgDPn(LY=%{QBX8ea-f3&O-Wpo%y)dD~=_JPjBw&fEFDGJUe4kCFp8vEjg7&9oJ|}=)A23L|$k`|c0MbWpy;m5B!h0m_P!^Z5yV{6_OS$M85!!^8{(-4rxDUBDilDbQ!h>axwAf`&<gIh(dWBE)$$QWwR$0JcEx=ge>O#H$`<&@om|37Au$$GH?*3b2o=#r8QJp$dcnBxlv{OM2?y%3J1SbUuDG`55OV!NFCjP7SJ%~xsIcZQC5YQiOuaJ=8Y8WCQQ~>S@|H4DRE!Kc*GlAWvh3H9)Y+(R63%V}>{$~`opobaLmxUY|{$yBdgPSUTjg|<@<L!_ch7JGTFyHnsOWh+SCKxJ=tRf|!rXTsHl}mnLgZpx3`EWENhCKq(k#D!Y#{cKsF&Je$`JN~K5@gVZYdNrj!QbZJHBl{2Tg8N4QMX;sWNF@sRc(LTzs>ynVAphho?&V}vOFFfC!=jx"
        b"1}UhyI=kfG#%7iGLuwaW+FEZa#!@Xz#@#Ac^how7kwvy}D;#TSp*@K22UV`z;K37yaA`}FLw;W-2i$*1s|qx;IG#VrV)U!qs7Zkw#GL>A;W|aIY_kq^c{a0ludz@_7~O&6S@hnc`wNSwYPYv89b~>H9rEvC=|QchQ!fDr*gLS6RyM?<XLTqegGdAhAnldN!72PWKY>;Yv>#PMo3Fos(zW{V@r07lMG$&G2WHF-n1;Py(|DAI{~U+CE~6Db)QYVDnR*+g{S@vMw=pcL51I|CoR+S!Ibi5{U)B0x$u{B9du?przEpM94wgpBdnrl~-a!9d0N{8ksW~=2w|!(SfaVAc=;*=aVi?LS1q0V`$ymKZKodz6t+ZDZJECd_YaWuZ9Pe|!2nb<HA4`T~M^9h;(pZ3b9L{9MX>l);06a&I5~WiZP|0@4=m984i^1|Kjk5$LiXv#0ydi0gDy4YF?Dz#0_#dqXoAupg2Y+DE"
        b"J^JD}3+~@en3n(RRL#XZ$xt<n@rG<XU&u4q?pIPLIiwqs@-KsCNbZbnN*13B*Yxx!<$O5=3_s`ZPIbH&J8$PdPKN?s&8Ilpo%5{ZiIZO<7HPJpE5+$n?m6<*Eft$o_{;@C>Jf?HO|;BrDX?+Wy7?{IR&iHc8a?oUEN6Y`(5IC~EXb~HaN<5`KK9)m3RUx%jvAfu#xSx@-8per(EsHr`i^D8KAV*4UQyaAK#E{w@=U}WA~J8fN_dv<1^+qQeTieRMbh#2AAoTXIaXwj=~!z_`#)@pE%y?<E1o;TIc~8A<+onJ24GRgtj;zK@>$WBe@!*USr<~MIZ2)K#w<zHxE-|scNqRmiWpUXLM@D{og8IJ5!j_#w_vwAQLHvh@SU?7Fyahd6fWRh&-QLi%!D52B@^YvZ(_<<G&^aIXi@YV#ck|9kj99sB)E$OEa%aM5Y!Pm7UnA{+bn-8qne;c6@oeRwJ54Gcvh1C1>YEQ"
        b"_AN7N6K7~+4<x$Psg|2|NX5boye70vUk}?n03^<0gT!{FBqF{coBI;<*nx;8(dBg1kj|v?oxG~7!$nBe=2`ND(iy?1lgk7!?~3Bble5xI6qYx02sC55lcN$S0cjH+;oc8_zbuCOb04y}A{*gdnNil8Or;SMlt4=tuxlANbMC3M;OeXKr(OjT`z2T4wveX)$4YZ|{Pnb~Bu^zUP$$txtKlMwrPebapX{Lr7kNbIg$Z8HY3zbl*vja^=I~ezja`6WRUC+EZhp-R&XtzDplHW@8NMa+{9lRHR635BGe7R$JUKnen_F?7>yu0BNnnL-C(F0aqj!*J#Oe1Fji|zn!LhwmI_z~X2^ScoN<O;M+R2`t(<0wYu2dgbPDo*~9kFg#V~p%J+~2{eVdeK2FR#!s2Sg6tD)Yt=C*wWDJRd3mpy}MlFfm^UV;&nfq*a6zpA$Ab#+5Lz{ZY*<DVMBjmxJ7QLGhpu$rv$gV~XMa"
        b"IbK(c-9=*yo@V?szfNW7IOL2`3Mt*OX0;aS{9LpIBR<c*g^!|v2YHy8W~<Jz@H<I}_rD_VRZIN9igfRTWhUPbKB|UI-uylC2S2f5894P8mXCaxMyd?}ddF_q==hFw)XHLm^Q+mYp0$|vPft?9a?}wc6*>DCW7@r<lJZOdVSgMN%P^xO2rrLo-Ij|Wp^mF&#xef?cRkmxt5(06{13v)KH{g!lufOODI;6z^;?)ayD{l?GJP92(g-w(W5qm{;jktcbXgL1kvKk$ly|Q_zm9&E^F=##|Ho7P%o2d+ax858W_LOMxC<&1K<Z^U<7d??63t%V*@)&$m0WK&8sWxg4j95$k~cf*cnR8H=5Q_8PkbT+#u`eb&>Nxv=gT+X7q^dY@^vYm+8q_a$I=YZ0v~V6#fJrq(Gb_iokDizbzIc87a6w*6D<r8n$9npkmwEMj2-Q$KFF(h6c!a|?kV&iBSoe9#Io3pAn+^6{L=N{"
        b"ZB(!=a$s~-f}*%y{`@K@0F|p7$QRcRAdBZV!x1d!8H)F~XsXW1E2kf1CqRyK+)s%JhUZRINjVrnoZ?b25GY(6fvM7T(~%--T)*#T!*tkiQ7>`mgJlO%H%(kYf~k5?G4n^G6k-!|?wk0eJDU5%O%ix;d#^+rCD;5DS(AZhm%ByxthSTRk&C!Pdq7KBpDGCj$MiouzCuS4scb%^$wl+t7M$I?`S(woS5^%RilAtCu1_7NzOsZN)j}ru=Ak)@?J#Z&z!y$$9t;xIBCMK!OLc_7!4f$ap#o=W%va%t3l4wNY5gx_*Olw5T>|j$|F@u)OMyWsEi~KBK0yp;;Nxg2K|t^x|L+5$W_26l4P(#WaYNSk%^ghC0Fv~*5o8QbVsOb6irJ*HMK3hP$T^Re59H=wQ#5Py?tJy82I3!&@d8H^UY?uC-^*^T#s6vcnF(~#h<%gU91H>2g5%tMrQRezt`AHDz5e<J*CGlo<F#?S"
        b"_%&p(5(YXEt~YSICzdzig=D4v2WfxR(X8D?p97CrrAMB?IFi6_(pMM8@5k(>2qNSMBWADoye&i-@<A64Lnzlw(cmJvdQLNNZ{uBo(}njHcmmk{!p0;>h>Q-U7wU3QkHaZcQWI@axVDtXY7-2070to+VM=;)Gn)KCD4Ge15RN|eAf$OssGN;HxJa}el1p_lUOnIId99cMKNEx%JPF>+>KzO%fjXnp<%49yB&G{ple?B3)h^^RW=I#Np4clc#?E9$2nL2-H4F%%$GQyhxBn9>Y3&G?LH3g%L&W`ep9??%U=v>{`f4sZD7MgCv=#85Yj=`r?VOD*oep3F@O#ywQOe|ebo%}4A$%TvePZ?8D-{d<gAjQ@5#!!wi*M51dm{8xAzrsQ>8WD>2KW!vbwpvdhcS`+@IntZKuh8BN(Boi=QdY6=zNtL=ylblYa1HX5B!?QxevWCxav;>CHYs5Mo&_52!QG3HYOsdrlJ72"
        b"2Ndc<v-fo?O+7n7+M%?LBI|f`d9>AU5hn~p)q@frluqrcTnWS%LkSU77>OE*-h^{!A`L*?Y`gH;?DUC-wlS49_G%W$5EcCwNxqsq!M?MToY;@kMRz<yE5A<bQMp(Ha8s|EdXJ3f$LY%8*3m&cQPtQZ8(;g*lJn^)1hjCf+RBM8A+hiYT7>gYq<gL0mr&rqS}nP|k(Qy9{BZO}=JTZDsNE$~nk8K1XI7is+dYMjI;IUa>-vjmFoZ|*IKJq9)|>TdPXC;4uR$oS!_M&MEaZ)`2w8=Kw3=6$AJ}=@0-%?X)El=+ji+dzs-e4<fgb+E%(=Zixlblp>&*$}ycYG_r{?dNN82_4JTOyDnyq40j`>BggZ;zD>u<@;Z>3U)>OYi{iR1uE<7?+WT!5&Avj6oT(&qE$_b7zG8uAZ*kaU6+V7DII;i3sZS4mQ@KViYo(q3a=*0o8}9>QCg$3J%w9WevvQCSr&IrzF4{;wxJ"
        b"JdGmH&&yVK(-;WVVPz%2_8`<I{hAP29Sud+|7|HYS%Q%p@vO~nE9*)0Y>y4*dN}q}pLq8?#fp(z-v9XbS@6mWuiNa8BTU65XiQfvp|_o3iA4tKAwl);GUkv`ocjN#vw>&!m4G0qYZjZ4<@jiZ#s$)7o}<vgfWsX`usMJjzy8B;u%3lS=5_%P8F*ZW^OQNHzp(aY!LQln??*iDQ`@Un*vC9O7T!01PWi}!xRjqI&p^q2zusi3uKo}q>0#hL`-g&jgvx8H_SU*#zeUZ6Xil>#fY7+y69-JKZAx~jFz(`0NAb<Jn8NWYW?N26wl_%SV!fToVvHTN!d;8<Y6e^6;}T?89Fan`fUurxv7a=oy&3|>NdwYJQp~Pg>TkhKH@*wHCpqw7MnX(}0FjCrhJNRauB28;pw^G|colGk#%w>EG<gA2+D+`>sYYS-!0I%DBk@SkWe1#UZI?iiHSh`UIMhlX25zO!b{|4zn_~g6"
        b"plx;1mor{fPQ(Fz{ajQmEO^2w#Yi#>6&l<poSfUMk*`VDxEniPze2H2bDzU{1VSb+WNj|MX@k`wrXx{j$TtFk2)p_I|GXcc5uO!ImY(ysbo3ntCI<Znp3(3US1h`Bqnp2z4WQ&JaI!h)DqYxB*<}adk{aoRHXs{*b1|0rLm3;Uf6?9;G5rk@Kui$LzCgksOv7JHTdpH5YI29cq2wJfe_fQg07%iQh(1Xfs=aNIj#Gsy;GKJEM5;b0^0OSVgvLiybzVqF+@Qg5FCuwRD}K(z#azD*q4am(>vJ`v-{2IW<knb57lEn<{C0b}XvK&!JsUoh2UT0MN@sc)HV=FyK}*;r#Q*}oqJ_AJgEmo$xgy#}3g11}?P7oOJgKh^|G*~yja8cM4Me)jrjN%QkYx>z^|~>bHDEGSE7+0Lz-DVIJ+Qvk`91-vH(nh~rzh1rE|d^wVR3-ml+fe0KK4dqNz$C=5nyo8*WV{9CbJ)b"
        b"0e0(%eNS3Q9BHRha`+gri=a#j;N*I6$i7uKnf*=PW<R1Dj#C`50&uXoHonRrL=9s)c0S^bQU`h34l$SUM72gmNxiY{$)Cv<8H1dWVbxjjjh3Q*A2qt0sH5&Bxa+Ew7kK3d;20K9XF;a;S_1OnvUn>cM?IC#dQ{-BCDqkcVe;417<>YC*@X`Kr_4iH<a@G^Lp1A93P*GFlCU?(-`^)>CH-N|m8%QOJsJ$K+;?k!U906S$bDifMM#2jTKv5W2Y!6d&xfqfMdWR$_qniJO{tGPiKbxwMP}y9t4Kszc^oOasuEVp1JVQuULq~scwli#NuZ+!);+UBLZeB+jHI^7bx{vYB=qtWAErJ!aZXAX?>m_~302Z0WR{)d`?{1biuE?#tbTZfmcAGVpqjC2`KoM(D~hUS>z9PP1U_bIfs5LE!KRtP_%rwl-;?Y}hbbqI<e@Lh?WJ%jl=w)OHUI7{hsdP1#t2w;SGwR6Pvx$?"
        b"^Xw%I_9$^(WDHcbyr17I9O0WTiiCoH2e>86wys}4?QkWGqbYALS9&I>whT}1CxE+Abym`8zLIOmDWM~ozq}_&bS?vP`z5{t`|7neZ|uj_W?@H!6ijZh^0E6M(AGfF?)+N8e{Ff<8vXtS2E+pX$P{AVkQ+icw)x;}IZB0(MIu1;qSK9uFv2L~>?}MtI%$rP8!`_ZA}tkhR)mqpme(u~{O#aYLwBv2D+4NtD!cV#maszMpOv*@`eWpun5oWx9tcJ2?W_eor8n|PiT-eI4~wP5E*{|^#>3%>rLPdk^Fw^qPRBFr>W0A#WTaDdf!62wOxuUnX-V3Y-^&M^iX*=7IwO64VKc&cPj~;}j>ads$q}VV)ot2gSgimiWvF3Fk4(Oxyvkc$jAG*YXQ+lG8_k1IsFbrK7pmN#&~x(Omq<kjdo*N&(`xTGD(XDTc*UKF&w5UqLt~u1mLVJikOr%Tz!Leq2AHrZ8<tGcp;f<q"
        b"Ic5N^#-FiOAIT?ID!h@YmnT?y7?w{35TPxwVe1;I{Zna1yiRHxM0&;E5H;-9HzkYE%`%X;lbqf+DBGC_r@+-R_4{B>)#&B$9I!l*jz#zB{gJteszNkF!wGaGkqZei=`~Os`wuH)qLD4R(YG1=C1Q1+g9Whr=hcgxym$O!c^C}w@tX#k+1Q6omE31ieFC`vwEx$GWv?NMz+^})X}J0dWC4CwM{$&M054Qpc=Z$)YBpy|?zlpG$yqrujN!Zkq@g5{GPI?{+sfcS$yMsH{$(ZrWBM#ylQG(E0}IEAC7|`2VV^Gk$&&R?TY`;au%Vh{^OcT32PGRqK%6gbXyYfO91h_`>9n7M4^!(cWN1`l_F&&~k}4K4I{kE~H>=!is+MNQRj8x<1Vx+meXoj&;z`(ruQaSJ65Y|*kFlA8mt;7IlqyDM$806?$8Smyk*2bDD^h`jfmJwaGocfGr47k`^7cX+f5sUf_FZJ~j1!8?"
        b"m9Z7cVwQ}SX;``a_9t(U5`8Goc|v}~pf)u60y>vLf)Sjzj3K@snV5?!J3VfC9?J(Er0OwZVO}GPgpoQg&XDT`zF6Qk1%aNh%|W6we2Fn`@4r_m7RtG6;aUXhg?knYb7yqeokkAok7q8cgB9-fMcWC~VcFNFD*vCbs+e*~JoI+T;JY2~yULMhDSr4p`X8B_YRgXF&23K$kx&kwmXVG_x#p*{>BXp3qtM4}$~~^NRIf%td->2IUiX3`rFcj<j!%Kk&CKojs9fCvViEfQcjZaeY~R1|pRwG2>-j{VWO>2HqWuG5=-}02^i9cblR%Z(_7-v~OPx6#Wep+EmUv<FGvMQJH}pAt+hB4ET3n;sKcNu(8INF6SO3JRW8&u~(H5v-7yObNUuqSCjSbro6=C!|Y^g3$bdRLAq(;qgPa6U_nFCRpky>!MTO-$QbiTL<y8)75z=SjFzWdjWfRH`_Keszd2PA#x?o|Lv!Z?32"
        b"gm%TE718M{R5V%-oo8A&W{9Ch6FNJ4cOtB$r#kp`k}P%zkUseAPX+ZAgDiIj{O=r9x$O^Od=0bWYmVW_7DZ?Z_^8YP00000M!-Em(<z%@00G56^_Kzw?_Sf|vBYQl0ssI200dcD"
    ),
    'f': (
        b"{Wp48S^xk9=GL@E0stWa761SMbT8$j;Exn87hM1XuF-C^>0)cmu0dTbC??IomcYLe#uWo6(PN!$@|3f?Xek!trG&Rft1cFy;`SB^He(Q<uD-}`<LFJ&KD7>s<i$L6eSI(S*~$t$I4abVt)%XBJnS5S@BrT<%46{+j6L+d$!^%5t`)%xPKgVukfa&NA2s9BpjW!Q>$PXwfwmaGn5xKawF^U-xz&4Ub9FuR$jE~%VxXx02J<XfQy7T)On2Zbaoe>{+O9tRSJ?edEuwFAAw5ZMCt2ue(|I_$(3gBS@~1{g?QvQI>GYUUPLD?N|7DSwDdqM6TjWU&xC|J>(NThYdhb={Z<!6_*k*do+rke#GbIsi3uz2ky2OTdjA9tR(?I?J&rTS}_<eH*bv~T8OI2(1vrhtBpD~UzXipde<Wb1|5Z53g%l*gx-Uy}^6{jN54(EAvSXB6Dd+m?02-C3T;m^*E!RUaGxCRC7U?&iH"
        b"FWlLyZ`fHLx372;L^J;rsVLg!q++fRLnc5KsrV?Fs)GtsFgn98SmOakU%Re>LO&~_%BuaEa8$=X<E*^E?2%w|(NFC2jBmQFQY;@~s0nS#3h7tmF9)Bp91~${-g!TMR2ZZx<xJG~Z0<~}H{u&dTOp(UhAf4|aVbWUV=7*_Ro>FmK?5C_EZ*6e!@Us%7=5qJg-M~vMkHiV_!|WuuEUjxFmQ~O_Ey*$)NAwi5$z~mnXNtBwdO^BHsZ~60z5Q+8364}eiF+CmN7-^ZfV$0GYDD&pke6l?VB1(%z43X*VG7R8OngMpa0Aq#eYWOD3^O=SIb$x6UPG;R|u?J=}y<(s2+`ASl)s}Rbp3LATC^pl>B}H#`E&3$vB?`hn#4;_UhlPDj7LK_`1rn*jwD#1&Sw<^e`kEI{(4c*PAX;oA-P}ze;NS>et(*U2`ojy%g!aRko&_OScq~*xf$DfarR;*w4TgNgte@mJ2TU3s$8@"
        b"u+kV0{Mp+#)%wY|EE!4cbQGXVT;;;GrCb=kKf9T@pa2s3qQ6-XKT}hBz4hRrV|~FculwnbA-Q{V=tZe{=bh6pN50DD5TC>`$Gs-V`v=hR07h7<Ge2UH7#PY*+kaLV1BTFnd%zn_b)`4W3m0bd3|^-Kp4k<g`6O6&1FO@|pZU%IU^UPqZje?Nc!oO3-)kwx#>iI1PEXv-WM34kvqx{r90$o}hzSl7XNhId0*cbou_q7Z5Yzn^Ve7E=c0;;*>y?BoyQ=@+j=NJ0lx-R1Ne25!Zmy{rpfKp=6?FEy0Q5C)M><JRg+b#h3}Q}MGKLg*ERPjjKa)m)w=_Cv*Ubtdvx+-%^paEbt?DE5&&VWWJv-m|famm<zcft2qd{k!ity{O!?zf}QSJ_wVIZ2=UMpO#@&?iDsPgXao9M&XO+cf28N^O6u<_|QOfINn7FkD%Leq^wd-=F5hb2gl;zZ>)^CvY%llz<ACe1TWH~-8t"
        b"-m(Z^`~<hLb!N)eQ~&?FFc_)D<iE&@0|YS2{BYJ~8)xsR<LVgt;x9#X;;6U$yZI7!ebg7>1H#bmLv*hRTx`q%qWlqbeck3kDx#0dapIF+_|kXTL*|=@F^(_@q}~*3AZ6T}KA3P0d}8trrTIF^17OZ5b2-XsXhRvxwY$SOs~60!rq{Tfr-m3n{}~SvPR8S`4k<kH#^YsnU<OFgFR@_IYfdEFogbg1fZ40*FbOc}uQ;X(z|fgRyS|o7;ah#W-EKxBp)#UjSm5>(hirQRc~*~=&K)eyhn!~uLau}e6rMU@KNw)R4^(j)+XB*yi-yvsj(8@`r<5w`_MF`^sNYpc4E)^m!%?H)$`>G5dOfE~z8*Ra+QW&<k$_?rC{2ijRXl6+Dfgvzots=MWi!p9Rc2rkjZfX_eLSw}#E4j~IdXfwxte>CU3s*{)7Kw!A7eU({8Sf{P}%L`v97x)EFTP<JFpNl&*!5C!pD3F$j)FB"
        b"Dj~9GgOK$2in7QU6qug%bQIuN*3P!+E)Zv^9X;b;(eMnBfy=rZC|W!(pAwAJy>ix4g5$V4z9O#VGO^6QE1%k%;by@kmKL@wFAM{@Wik?!_!{w*8Q51wQ<@{LYKWbM8wru;;Su&zjv0k6d4=@UJIvM+IcGF->(F3Po068{vp<~jBP~b(?-_T|JKbHY*2=mth{Dm~?QL?PaU3?1#gyiI{RHVYL27V||2$zRptgD<P9somn>Dd(Ih$~R2|&}Ujz}^yDm@ckb@j5VK(f%mUpp35(2r~@AYRz}z}18|&yrnkKNhhdRmZXPDJwH*&LJ~|SHtB$vj<*hoec`y=)!Odm>OIx@E-sMQg}{!p%HY%W-RcqzbJSf+q!aLNXV@AN<g-FAXFJ{Fc)udy!ic(f2%d!eEbQHvKjDTPjOWKf0i0ud}wf+jPH@faipXG`!&{qYF;p%628Pj`@VBQzUJVTLvi&vH5ow6z0QKzK|Ut#"
        b"5^@P}I8tYRE7y~-Ec33JZs55IWI|ukFAzzT|KUa!BKDt-;Y+MSTt6W3-b~fs9?C*;EiSjgSXnAMO){_?&2clqVk?!HCB<!d27*)dMi{I*nz(R5)#F-(Z)F64WKT2T>&SVTI)bjA#V)lGnzHc#E#1{z!^kfA{daZ}UXwGq+GVGr?*0H$t!bppfzaDk`~#tt8pO#N2@fL=sgLuP?+!BU3;rYgtYvyxTQm-<!qw^#rSi|uTiGU2Ld0nA)^f#JdwDi#+-2L=g!yeyy=#{OTt$UQ>Kk@kK9ShXvl^-#M5O;FL{776a@?%k_XM4`psu?lO#hNV8UCu-ORSvkV|V@P<Iiu9{XC!4g0e|U@oF!_{p+?zifk&BQ>?pu8TUrKPBDxzIdaVl=Aos_;u5ZDp632cdcaPTin@J>8Tn2sLukg^2KVST`?;zN8%PC!Bd!vm1osn;4X1FVB_eFc+UqF9ZR&)={ebAy0CgaCNK~Z2"
        b"(Tpbr^T{`43m`yQ%o8y1OvAdXBf^H6CpHtER2UxOXAMiWkuvz^MrAkK)}Y^JhwyyeNnf9-k|26^U8q6fqXstogTKRR>OhZpEkAYq>g=Hlt@-k};H11bR+5;)^Q8?U0gSg`a!Ut&zg-!H0lVDZwpowe4an^wMIx_Sm@ZbP;99caXH!D^gzty2qcG3YsOiStv+>1_Ri5o8m{D%`Nz2f>aZzo&MgQW4ceJ}xuVz789+z-AeX<=UYM%8QVw<_J1~OL7#+JUJ9dQ7gUcr)d#~2RrBizbWVl?!>Rlq%Z4X$h*4<s0RL;GOD->SCx<+iIm={Hzj=X~|uVNy<o7!~SXkh#4E7Ki8!ac-eT)t@Fvt59Qgjzm<;AF=&IW_tQV3)P<hB7re6@=9B20Liq{82fg~%kr1t;Iz%E!bfF{7ZkfKg(r=O5U+c7!YI%ZW>ey(%!cED+u1&UY^d7vO}f$>C!n-i=&qskLK@T#45Y}U"
        b"%NWC&SjA2?TZVLSg_4C;NB$)^I=7o6in`$;ROd2OQw#Sd3FYbb82c1u5FM6v&9$2amt)%)@CdqgWm8YPF&qzHBQDC_v{hD@Jenmcl&<38_-k^C$xQ+FgHs^%wB-a}L18x-$5QY-e)<?1GioH%3?}Rg%EGE5G{Kk&Blp;RwFDHsOUchRjXT`hOGGA^*Nj|&2^PfvANJ6qgfQDw`mj(sQT~s!CnL;RmOgP=TE+uZ=-&GMKv2ozMMoH;(sT`EwrLMq3p{rE{h&cpad5ro30YH0|87WXYzyePyLsal1Zip}9cE~jebTf>Q|J8|PdEx%Kuc}hVBn$;LPn>2eLLnZmw@7Nvp!hHU1u_z`!3W!{L|64Dq&Bqr~46n^Wxk2-@7ruTnwTXgAG9erbFkcOY3So5f(cJupblb6`lpZvG*rdD-_1h-=Fl7vO{zvBE{2$VqB{OjsWx&Gm}|tyB^1Fr?4;tN$hw@rJ*f|YAbMC"
        b"J1KWU0p2-zvrQ?U7#o6ZMJ|0O%CqBU3WJ*I<`j#0^|KA$;w&fN2jx`Vqfq9BU`Y~I3v1+_ArHkHAvLU#XL+;PlmeJ3`g>)=CP=cnf&<gjfiseFn%(JH#(zo9&t!#bbRVo-HL+J=sDdt-h-LJ~*Um=RsC>l+*;eRu)n+PLK#|LJe`s?@o1ahGk*Az#HFf)SQRw~~`-yH&-e$!XgN^;mjRn@zu8>9uqM>KwPKBmI<LD^0)U(_nSFXNOsEqx|K+rS9tnHv!qQS#lT_hp3SU%@|ALX4Ggr2X5%(niQ_ks=h{QBA!9@#RPNyp=}d5J7^2vrGJ@q8$_p0nI^L^bYq&TnD|WP5XEO(XXU<{J(DLF6)kQMpLg?ACv7*jXD)gcS;TTP5>8S+9fQARTPdOrU6Fzeu|1CXDgTdkXyawO#c|Lco(fS*f#B3gq~SSS&D%$T8og0yZSofy02@-x)cB9W1dx1_2ejbQf43FESsY"
        b"u&e&Qr2%o1rZ&qEr9?$VCDSPpTAsdtrW<9{W1EGmdMTZJmq#a!<+m?DQ4|$fu~SLj5(i;rjFE{l%={bTv)DCbbofz1;WTNT1(&XhQDTMB36`c3En+qk=!}?k{A$9%Wd`Jx=Im*|*bHMA=tP*&+<8{u5P{L`Ov($dh9(xo{I1S|sys0X*I;fy<=8!PR$P+0TUB}NYIHdEvD)2W^#qL1PiY~)WR%-T)j2po3KM}aj*55MzAYO-NB=N*)fo68W;GzNANmGxxb#A5Sml;|UC6Jr^bOlgK!CMINP89Wxj$|OzllDGkYu!L`yc7(pWh5o*!e*3y+9@QJXOGI)L(X?=A}{tJQHQ7jOuvHj;cgFp#C8>?-rwa(C9=r6Pf(+gTtGkC}uH=cl9u*?*Vl<I=bY`$NmvJVT#{5krcvDDW^B#tYQ!a->no07@=%ppLvQGSuh*S9^6|PhqBz9PuD$0Sj}M4;QJKb2#^~fmI9Vb"
        b"uaM>erWLo0f}VvDNBsns^rxVP018P5QPdJI{CAfIB&IE|p+$}xIE0Cp^(rS(jlJiUEe_#qJ)=-(@frO_UOwx%1CSRDQMq)&hDPXPwI)8rc989W)|?oB#r#xG`Fuey>q&3{<^52-FgS6m+D1o=AG<%`2~)=c{fAI|N2>huTS#KBLXQ|>G)!E^)OA2Hic$|~va)e<um{<IQH(~|-XW&Y6^jm|lX|_9SRpVG9kdGYgtLvBEj_FA<dsR)25atx3f&Bw*iNCE7Vy}O@qHyQ*q=wqlmNp2cuJ7Zmc!^y8A*J%+=n1sXhVdXp?$LtUuS`?_JS8IdG@W5fB4FCZGop{i{t0x3vc%pJZ{fr8`j-%Tjbs73e-!CVrndmb%gw-HQWRU%H%fyKWJq^7Vt{Yu-cR}xlJXbY|L@UsVAJVRTrffni{o~x{D46Wd%;ZgX(Wv6LA!dnA*L;p8zDAh$r&Q6>9%0QZ+Db6!B(eo+o3V"
        b"1AhMdrnx8M>Du5g%DRJZTWWSktYvG}FB1$T5`~~=f*EE!D}6s=77j;PC1&2x`%=n+<Jv-&ipGTqrDM9$_6!&|B^k<_00gsa>2C`xf~Eo<5;fXu9$d?qvz4A*-_h;b_*mBk7j(gJiWn>EKdV^vUmW;1b;}!!GkU>_H&~<o;G<ex?=?6&gVed25@Qkc>G7Y`Xrc2;%EAviP`!2|oP##IIN;0N2T<Z3`4<<bRg3U3X`@)QXY%bOb}R$Ti3Jk<8%deF0&(%77U9j9DoxemNdmzrzK}w-;|>;f&@rk)EEF+RH#alM$VP!MM8t}L-ov!VMaLvjguO@|Y~la>G@4}3fIMyjnQuQ~E|Yi6^cnY)P{3U?1IZriouuy^gAczJ#|t0CT700$SAXg#d}(t1DCWLf1hKoPQ-pE<jYPZOe&20M<E;QL_AZo&EaBTF(oEEm=}f#ikHNGsU+zhJ*QMkt8@mT2UHXU4*`o~z{oabh"
        b"-P6IrjbqbZ>JaDLpGKckB8H`=fMmuuYl*Mylmomo6vX$c-d+aUv;y&rW4QJaFiN{F=>cZL765jG-bth)L^}$Xp<&oT)G*8U^IV=Tn`xfjt#|VNP?;)4ndyY#c(rYI5??3IC|Yv$H19eQcA_Qyc5_3lcA0;X8`=mI9<Hjl2hr6aq|UI8fHnKW@q(`WS<=QFbZWUI_~7PBZ_-PAzqG~6-8JY2=Wmj&_r=Vg6Nkc$Lpw%`kC@i2ZTFf~%0oE<HhHw<^s7&)t#TDU0^Caa27;y=e2H1KY?^phBAnsvsv06tfaTygHWF&%Y9MxePNK&y=G!ZN#6&|*9!`kkt<pb_m2jbJKw2jb7tt<hDf;>R{znkIRYKaV0$xNEt_Y1TsKKwdKlGbv-C-i>qawKl!S@Fe=~I&DHVU29Ldpf8YjtMAIdf*wgt(P0i}Muqj7X^1m+0)LX5;r;=MV1FtdMn`N{BOiVw1rd{P^_`Tb6~A"
        b"i#pYwRq>hE0~XbD8)sD!xZO<Yt6%~CoSzd+n20k8LY!_uvN48E+E$c?o=Hrlx?n0E=F#%!a)1&nlbV$H+BK~&1q20J3^c}KGRVucJo3YkEzZg60Y^+<0>_C_Q`j?Z=@x<&>0(>4N-U{gA^sGn7hy$!c!7)ECZV--1J(pcLi;(id||?@^saB&QVmOk18Yk4>&%HVGR}(zneVGblNXq}w;}89zwfpqvppTZpI=zLO=^Q0N(QF3B{-PE$SPh;q&9{7tkm^{H;be4Uzu;WZgrsNTj<6}`H82GRL;}SZKe*s^mbN!_;EnKqlNAbfsAV2ji7ONi^4zqF~LXvj;-0h_Na{=oNI;Px3R}nz!gDE6BmZHOFpk;f4a_Jq_7LScCk6*GBwH3fl&Z)uy%3btOI>OM#MSH?a-s(7qPY9oZx8hK~&t|x&*63h4|$L|5@R*iC!uEY~=z)QKf6|L-a2-Z>>E+52bKyf(loX_lOMa"
        b"4TWN)b_zBYb}oOfX{@t^WTR|*$v8@?XH%4~F`&0!?`d^4PLcwSU<+na*>0!-Kk+#K(ViB+2tODQ$%PBVr|cr`XMa?#-Xj6^-j*SUr#pjoeAt*&h*w>c$d`O(@GU0ugpHnS?4s@ME3*@j3%(i!UR$UtJLt7weyg&Tj{E~#`#LGb%Mia`5NACB)>T`OgfL3ztXUwmV6DLNw-f=t^5^!{s}RMWvGeqsF+7iV<^VlM(X#sQ&Mm7H2QWD?o6!NOvJM!}T6wlZk7t!rmPWr2pypH$(YW3mo$gvrDmThY^*_aV^r79ZVw9%D);$6Bn<iCm&hSF*d)HwA@k`zYF$ZI@fME>sf}cafHSt0F88&5)MJ<3XsRc0i?NBi^_Ny~hH}^{%MJiZSKqPE<&1r`!Wp_h`io0L9^Uk7#N*TVMYNr}o`sGg(axgxS)V}Dk64!ggDT;ewKg>9j*0fp#WRyYjX)HluMN4|l#}P+p<kJq("
        b"IiSu2@j8NVgJ3R~NaLhS4Hu4PsPrvR_!oWw1Vw=WskpNwb?P4HmKh!5Q%7Ns&tcp;Z8F!~ivovu+bd7vkW*G|v{<;y!t0+lCkD*dFI_g@)}!mB7}B6&Nh-oEFS_M%qO+J6AKGI+X$vA^)VBwRfvDYL8Vqf^(@<4mpt259U|&07@I)aF@Tw^&^MVt6edszIGzs8<lcSi>#W?w~;U_k>nBY|TWF@aM{1r)A&M`W75(BzXG|z#fg12o~iRT9LX(6ra;UMqa)nlq}f&o+HaV+^QM_~{aIYWbI%sByo$S#@3JK>3ZJqM4hOUSMsP1CfDt0$BC&B(5?EIld5;-t73=FUm3*Rh6iv8btxa8|HTav*>mLeAA4innDEgV?&u%d!u4MH#{VTS@@Omof5X%UQTal8~|0{y!&(yQFcd^>e>=YRyU-O2kxeJVA7}I0_V^1V@y-ax*^NJMhJM)n&YhpJ;miYfx^Gj?}}p+a%p8"
        b"P6!4oF2Yi5M8k;dGOM#m$^C(Z8TO0d6IO0KC)D$VN3{8-q%akMh~AE2=xbod7#l3ZY(~yv2ZCbfs@;Ic$g4ju=Vw`huDv~Mq6lIuT+Qjg)~HDu1V1)61j98AVHO|ij~j;TmkDcXfbR$+#4$~0&e_t|TQYXj%Yq$-tg!GvbfLrrgd-Xj5Jwp9{oZtvfNYhasK#k;F8)2)Pao_VGbtgrZ3$93+@#h1&;%HCs;m<;K!@|>8nu3P^w}xN<4WA>hn~Y8<*5{@G|zFe0~LwUhIdwd#8g)TDU+vGp>X0WsiP*;dIpy1g-?X(wmYkv8YJB+@nOK7l7<k9#mJZ|bvxL2@A<iV<v_D@nwio;RcXt+f(K!>EBnk4fmkHh*x8))prWKW2gg46R|u%Fa(%^;DLzpd`@u`8vfL7mu%aN3EK%fe3mSZOUxn|2Ggfv~^L&DZcQ_~6L_BRhY)*@0rp+yqxZ~8p_m7U4My<RDK7xCb"
        b"R<Dy8%BH`vW?5B!q$iT5$%NCDHRk(i<#4dlg~8=Jw?y4u{XyFK9>>sM9dHYdx3Qq!4AdYZr~v)+9C|_W4C^Fj&Salw%|$SkY1p{W-SWw&wTYEP&%B}NOVi?`W7wZOpTDa0P8F0?W$j|bwPGcVvXQ1r_H?<e99{%ZCI+#?BRgN(g3>g{7m<?hE-$9amql5r&odFpn$e#LBk4vGFLfii{Aw(F9v$z1PfV7d1p@j_TqO56z*XO_Y*vQmqkZao={VBDwav<s(-T{|ZcBic^^{O8th(f!elvI94m0LP;vQC+28YB!BP+M7z)Oml={gZ(rn)rgwfT_l#6bDZ2csly!Nk~@{&o>{W^=Xdi>9i%3otbFOB%wUC>@LseH|IODu3=*>MZJxsEoinRM@}GNFwhYPdD=xi#rN{q`8dsg?%6b_Tekql`Bil7Trh_Bm&{LFU~P0HA190OXUnJvoBl9?3nEk3%PnaQSS!1k%~Zv"
        b"7u)A*^Sm*Y(v?F=GCdP(kktoF3Lk9a>l|dm0Q{W%fLbjJ4Vo;&9ft+kTH1&I40IoC?gWyOX|qA7%^6k$Y?%jqxVYP*{E1{VhAQtm*WHZonZu&cl}6tD=_=!Ye%HV&h*YntT8#gmxR{mrm3XoNz<M1nw;Zg>q6V`@@Sm{m>?}D1p4N4>08pB!5sDcIYqz#<oQDT5$*k~`b^8CdtS%Xmj=qM;CPZ+=(G*6r>z?;01T^5+c8p&SONROy-&q2UbMQ^_&jd-}S?4Is;Qeh-TjqT*FE>ZCQo$@`h({r!197mgOZ)27p}rB>@ik|5CC=uuNaBir9uE$FqT27?kPJlBX`01?;E`br0NdD%4416szUUlSE{k!`o`>)1jcxEI1ExB2fe$yp9RDY~lty?lSWVbI9Og(qYPWGV#g4Aj3K#yAkbi#>Ko;u2-VoFv%Dr2Y_MVlBJwo&YA(g@lRJNT>f}bq~Jaa+z%(F#WP}=3!"
        b"feFsV$&+lK@S{#mtOd@7J{~<dLjFq|-D$$pq218Q1#g?Z8!oEl|Mc)neQ9G(-vjqpB;Hyxba?AxS;oqQcSyBAV+Q`tjoY&G6a?{loH)-O7UE0hzq{Iie_A7smGz}hnQR+!wK@NA^x~`w-=o~s%pilH8XcHngf;q61^l>H9lI~(W--0ScAcnMJQq!bJ`<JIVzj377I(hLU)v#&**8nfNsr3T!c0b|2DL61w4-wv2ar|Joue<0)B<S%>JW+pSj4IcvQ|(`dUcRZ&^m#jh%y1;g`I(s77fxZO;1mzzWG6?eM)*caX7?PS|@<_5cSXSb~?6)o$fA<P_+lwcfzmrZ7*Hfl7KBd#0-EcMZK*d?Ytjh0ENBAz-Hopg+@EeR57wY>Po)1>_rJe|MFuaoZ(5C?GR<bPHbUtnt+dg1g8$M>$zR&8@c|7Ap95^%|oS{Yo(^N4B4|B;Mr3Ee__J&CQX7gNp)yzCX;Ty)y%&Q"
        b"A41jE9Vy5v1}>fgOh%G_&?i=xszfAI+xET$Z25xW*w>EnVMfPX@=4$^ps(I1EH?-Vps|GXHC0~;3;t%|G{k(0gM!=Sm@~muE~iH3u|QIDMR}GE%;vHk(chVyO$V~a49f1Mm*wX@%sw#lZV$@Cr5k&cJb*zL&Ti?t$P<;-8<`P`+1MP>&~QR@={ATSaNXtE6IV8NxE69Whg;P>RluM<mD0OSU8@I@r||PY@~>^f<KMEog>kQY$7os<@2!D$cWQJ37WNT^cq8_^Os5)=0j*(E+ZPEnOX*CTP$9^zb;m?oEFXFZr8INNtWgM`7?K8Es6Urb%t?G$shyc7IYp;x^&X{qU`Ec)a1mA)3}0u%S=YJ@GdA^V5YnNF^s4O_ckGHhr@Rs@#id*S$`IJwUs%cMknSkjGBS|I=iVZ1y%LYi2T^b23a;}DqGxMrDV@r=sF@vJsb{+04Avy=7!zAK8cVB0()BMjJAwl&SA)0?"
        b"xUD3i3Z4@*bPO>0mT+GHmr!>Yu#amMUMVPxCVj0eeQD2eZ0~zYQySR%<`@x0$Er0zFD+U3-)W_Gix^)~Xsz%mb&%thV^a`wX%a-%YwRoX8N(%Il=p&u7-gyTWT9!`j3@*HdE2azErvN!GsquRKH7HX%XmJCl!Lo%Q5?s+2%KpKbG$<s+#5a1d-jL2{`EE!htS<t%Tf{2!+S!vZa<eeG}E$h(~6=yiz-`3k6YC!F{YA2i9Imwr*G8V<GvgR$~=7z`rclr_^_6aR$p&0+SIL~NE~e{<ErMrw3kJI@ye`|!&_<LKJ|}kSrO8U2^R=tJ^ZlpKNM+-Kh;R-E64NcEPI4|a`{d@bedmnZjlc?D>BI-oq>2>3&ZzghnFby9-#^nr?%_8#RNjShh)s2t(_|U7Ks~0A1doMmNo(m3hOm$xHBZN>a__|Oh{1P)9<7A<ohpkJ(Hz`#*=UINZEGZJOUSz?jqw!|BFQfdr5##"
        b"A>qJslcLNjwGhnzO&ZERpz!w)9=*e(peOboN}rG_j+aJy>hOf)E;>KZxCl4Akeg)vyril`2RgQvxQgb+1dy+!wncE2YSB1-lvdx14Z0{T5`cWqiO?75b{iaWhNMdrKIOS+D-L{VxiRZfzs^6S68@gnDas`7C0k4+DkK84LU%cPi!4fHZ2FDpKPOD;evjLWB?S$1N@Kwm<V{?E>y|PI2L(7X^*|YWf^K^e4SI2Jvc8dVJVlg&^w++H7gTg_V$2CI@O~RXb?>s+*uHd?PVBI_!gmakq#aM`$<7Y1W51cPg;Uy|Z?H+e%5a?_Z-<VcOnOe}Kflk$WZI(!ev;+{$gN<AZcSV8>tDEeuJ3<tTR|fWp5%KW8-ascR-tr{3U2+YNr)6Z06FQZs64|7rM7cN$-sw4dAdQ0b5`YQHjCI<NU^}JpE`p7R+@=+G?M0U20K}|LxC_=xabhIuo-XcXQ))J;2+JSypTV<Dxfjv"
        b"DYV_}E`A4ar6>-s@Y5liNT}6~p#zBCLe$QT)fJbm37_dxWeq^Qb%8gDkOP96q^GwPUcr}NW2ucnOp#sqdIGzZIn*4nfauvnX_Skh<6s7B$j)n_J+IX;N&-hJRg>QE{AaW;Ae5;WXk9^n<R)V47nDepYJa`drtrQ|ltX)==LHrhDL&|)6ex|i?bXK@o(SPjze02c=Elxkhk@4~>^#PLVUN%)XeLx0w|{4(q(uyvNz==FGi@>L=uC5Z)Aqo{!-OW)dokK%#673dn*7_@TBY2v>8z>qCo@9v1#%hX0(yt)p#!gfK}}CP=VIyX?TEmDH8H3}a`YoFX=K`<@dK(d^{qSnyM$xE_zwj5${bLNhs04*<g4Y$?QMFPpSF9sMIbCe_V89dK}}p_CQ5v6D&;8#cF}boalv#R8uJFd`f?%fuoW7$q9VBc=%ITW3dO2?lad(E5LfHr1bR+}Ex^$CSvc0vDinq&huVw<>rqDO"
        b"b;1_8foqFu1X9xUSy!c}W&hKrdK}NN)34*^Vh<ql7qyI-5&I)v5#WWAel_=`Zp%!OjH-Cmht4*XEe}O^2GM&}-|N9-%aVwX9Y1*o;WT{kkU0cXiBnPZKkZ1zqr@sKrVfzjQVWF!2FWhNZjABT*QF&TXEXs;Akv7e!j4>;h1B*Qe1Hr2yRT%9Kb9ADtPt2r@4!|Z6Li&*NG#-s$XtLeBo5@{lUUcU1^zKU>ggVVkKGEg_fb|#`{5){c(sbOow9n+OKv>NW_<^PO3uBNZC}OJ5*Fy~K(x7#vnOrCeDCCZ)w(f3E`F2$owUkv^%@gT7-JitE!%g}8?q~TsLKeO5S~=p=i2o=_k$NZ33kHrLZe-1I2@@;*-0xWMz@e@+i<bxbhd6=G4jKt89MCzWQqrV5SqO&{JD654kLXX^D^c|=|J0uiGay4+IwByJPK==DvCI!#q^(b0P9$`us6s^?7e`xk<6{A-zlUpSl2mb"
        b"ZDIQ0Qju#S$#5jUY_=PMeHsW8DzSrltM}GH*BQqycHGdvCWqiab5*LtO7j0L3AQ?E{0mS{{>_~(993Y;IlWn-rWO~RkuyOjr?Oy|r=LamuE+fZ9)C@`KT7>IOm**fp0_eVDd1`Qw_}kO6UdlT3lBTF8#GG(axNpsj4l$;Ii}&W*usH}g>ckzny3g8yEBPEJ?z;lIwrOihdHP!j*;cPV;+{@VlV|rD8&$8&dkV@Wu}*hFhBfz^SFDsgRATMezOIKX=NWa0e-6c;R388?FktxuESqyi1^}nMR_KMZS!qRp8<}ApY2MwS@9jBA_l!z<(iFYeN2p$)j>z9{&}i(Si=`@LWl4W*ERAQ1KA~YT`o|Uw>217yG>PM<4&)U)5jQ3DspTQH9>tKXepVd(NBe9mlZ8QMh?~+QeTQ0xkdMnd{VdZiz!4WfRH~sA4A6i(7u6=K5Z`maFLepMqrG&w)v01W$m}2TyT7^^K(RV"
        b"xHBGc$A#E6&C8QYZmSX~k8g{W>iJ=P!}nv0WDJG%zKS`gR}ueLP#Bjt^P|ELM1OtaI*kn)6A_RX>4iy+F!m3e`6;@2q1O7?qKM|=pZju(TD5MaqL|7M33iy>aDy|y@{L5yYC!fxxhgkLP_#tPuLfi#bpxD<%b<lExW6tTvNHifq_ov^zqq{w<P7@b0U@R#T|#x`uzNeF1xXAWD^g*RFBusa+kikRn#m?x2?ui$*EpM(5Vou&g5kI)y`84SAERI&-+54*;EgW%IM~t&0SMiCLMo+CJFxR@;Z_vg(?EQEs|g*ZclW{-;{|&uTz#$XgGHFRG&5mRJ1tQrgXbS~tK!n#GGg#^)eZ{Ak@`8^6irr=CsLZE#_lyg0DCvPcw2j>k+0dkM=MO}wHP+-7FZu`6OeSN7n#)~3Y}7OddaL)|4F3A8D1k=^7`f-xx)5YS=l*WFi~8WD$$X!ilN|?7*v`D3*XW7*pkyxk8L!D"
        b"8KpzsAt5IsLH-{~UD`peJb1Y9?_j(CLup`I+daE*6>Xe(nU*3eZ9Yeob!qSO6aUk~icbE9ZrQOi9JBCgnCXT&MXfPAcWd-i!Iu*RG*M00YB@N2{*UX3*W+8;Lg}-%zOBh^-!&^sZ4|#rwO)y^M0ZxouyZCVrW!bR@HM3K@gxGJ^l90b37ye0@CCg2)OJg3Lm%ijg<HOJH}Seuk6x+bYfeA3%12pdFpc!g)1g=8??~*xn^n)P^9|KN8sM2-{oV^6huorCbyiU%x__wwAm7fI*gTh(g?6_1EkIz_I=fq;gOE;)5R6O+@e|I=sOaoMvXnz`aS)BF>(jq0xphO-`o*AsiDTTxhmAimeqKeCU**+IoYCmGhDxoCQcQd`m?82{12uGH$_`5oe1l>b6&x4EYWl9m*LEXoX%#IaMTA^?(7aC~itAoZJ~m90M6wgR(4_8(@B80ND&-2!<X2WM*w!4t`SpTEqOG%_Bsl&0"
        b"VxlJh8R_@3!6hTDKl!KYxeHE{!VD#Fnd|(h#k;r({(2^JxuAGselkfwN~Z%fYk*iz;HwM|zcDkxCKk_4`pOSAocEi-b@;FpMU1wcu;Eia1=VO-4~!EDA{Xn{6;0c6vRq~g)KvEPX`Hd;XNL8M<yZjALDfZaEjbl0qExJ-IA&4shP)RvR<B5{B7lYcdJUPAf9xx#$!v&K5y-pV$f<w$s%c=&cR%k6e<_;^`vtOcM`pmGI$jK&LxBCL!o!>@1PfubHXO#7=YCRt;nM5tR8pZJpBI%$t}0h?mX|M(2-n6TNvL(n%n6QO(Cw}VuOskLs)A>h=%8daa{+PSd@SAKGT4?$F`%Agl*D^R7|NxsLHE=lCMHCx@CaEr*H$*j7*Un{5{<YnO(wKB)}ZA%qSH2^rPs_dF`0;yu=Tun7i-FMJ7RrZzm|7k1%DUW52~)Md6Y@(_}(}82DGr7GH=lIq~b5<l&R_Uai|XhG31<b"
        b"I`u^;;j>|g|L}MxKPDB#(O|%cRd2uar1Aw;iD|m{HI?0yc_iLRW3zpGBec4@TxBQdm+hXtV{o`bRtMz!rzehoIpE5uWfp+|2@3$Q+}EC;%F=Vfy~~>a7RCMXh<uPV$4>B8*0$2}xtiqTKd6AF+G<MWC8ur;UmwCF21z;E7sJH2{w;+w`M7`NG~}N>6TnPIPj2S6q}-8tM^3`&7sH%GUiKB-&Sx|pKAMg}%q($Ijnw)AhvnGt9!$^F*q#n_!GW{7jq6HMGD{P&`X0M~{*Rh`M&+x`I<XMJxb08ID_{MB*ov2;eGN}z5a9`-Oy3C?irjtxHxS``aMyjG>rA+z`VQC113h*%Jf}nyuapYQW<7h^i`U6Lc@}y;3k;%d^u7-9Yb|9ZX-5mJA-p^ZX38ch!9NQ6Dh`r^UW~p4J4Ke<&ru#VktZ|xRD=u$S)1J$LU?j{-dGYxz@gIy+zP>OQB_pFlf-m+#$*(WrmE$2"
        b"y)v1u9FbI3KsiV~UX<&!Iaa&a^qMCYTPRAS$M2LeD-H6B$^a{(@R^j(^ac92=?W&2(FG5Q0H1X`6tc`W;$XKFZXb*Z3xtp=2%45>RlT}TWJmDck9ns9di-7(UPg+R%rdnzKjz8BPymaq2}srrm4GZ<+u+QvRL}jt`_Eq+2S_>*%!M!lbDtXPCn9OVm#6apPO6~EPoml-?r0w`6tTvksqQfy`*WLE3KtDXKr_O8h=^vNpgey@<99vz03$mIdIAUuh(ssOBT~J^&1w-KXUt6$jhy6}@a2_5%<3NAk{#;EQ^lxM&K5gB&uP!j^A}IPl`XwU$>l+L<6=~ruTpD0)rVZVAnn(U_{D(4GqsFU`b&SzZ<qd9*npOkG52^@MW7)X^jcPqJcs}QedaXRjPz5j00FaHm7W3sB5}>_vBYQl0ssI200dcD"
    ),
    'A': (
        b"{Wp48S^xk9=GL@E0stWa761SMbT8$j;Exn2LR|m?ky#kI7IJ?UBoR`w)ic!ygQwuTr06`b9$X0$t*&y4bO8wGgByZ-4HU&g#z`1x-cYSMJR8vRMU(}ubOh^b%XBbgrv0lWWt)3mZ^;I)frVWOY|w|Gbuq}U6DO5^ou`1-d0_lhr}7Sm=<6T}blaQZmT^ZKiHd&Cr5S$icciY{vRva4Jzj@g9#0%~{LBg#&B`as{jW}>!X^i$?RXnmFUZdSy7o=;G92?hu-#!E2N9MG2#a{tZ&rcR@{vCPjNK2@gbcX<)9kx%W$xIbj3l57mxZ@G@?3*k{P`5v(C95R<84_4KAFdx#+(Ld<&&YeWv*26cvZhCi|Y`|7k~g6tZcLsbsVki0Duk~&4Ti4;8fhY;<R}~CqX0JB1_;wPqA`^3&?{xg6E+vmzJ6W>AgKD65y`VQQc$1HzD+0R(SW!Ae~#t&iz1uza+!F6n@+KB2-^c"
        b"iwI<i$jfttsUzJ4c$=KJIb#|?+egv;k{b=(DFrQ-iR+l5)u-z?px5z19fv;@bjUD&bKWitOp5ekp1oq8wO;@2F^sHQaY`-1ShwgE>H(;AB0k@|PU-~T$us9&LLT&|$ElfA=pyC5C+ts?z}+IM0Mkuh0EOG#;~U4%VYtjxjBAuByot%tV=n`QRjBb=NP1I?QQsb&lam4@SjZm{nx8nmV2eRs9^eBB-C_KcXj3l#o)Qot7O9wNKQS;&Br(rr1+>0z?!l0Wzc(;m!J9eecF%aAoHl!rlP=n#v#2mypbIndP=#*-`h*Zj+mRmK1XkIRXiT;B)*O*lE2}1Sg`i3gKRx5>OuJ#_w}<>*2uJn-a_I#7pJwIEB7Kz!W785cKl_7DZK6>q%i{fjY{0~`uD-bXg#Kpeu@7m<n5tftYIiI6!mWoIafDMi1I2@v6Nu8#Ut9jUi_7tcis;7*`OVmZu8GGM%j?@Yaj7z)FW+}m"
        b"Jyeo4Pk$ZS{WmrTggft@Z6`8;Lt;;eW1*BPq8TTm^xHGWiy{B)er9hHsI8W)Z)17d$?Q?$^)+ZLc8!ND39t7~87~RcT=ow%<-W8{(ZXx>e>>OrwP%{OW5W_si%UTi|5Az489lZ4-|FON!_O29+RAC=j7L8_6yM(0z_V$9DzRYM=m^y;-E#*ht4)uXRM8auDQSM1gy8mpgG@Kf>|n~)SxlR73UF0f@h+&cp2gdsu#^zq{Xoimf89yUdWN2oHrKAGykA1rk)>J!feaR0icyn-aS~etgPa1{Kn1^db@kv;A9vhkdc0&8ZUH7L2n2@oE~HW1>#gTArnA^2v?1+rr!SU{HZF=f_Th{5?9R{tG_-crNFty|UPyhetRbjUkY*Fk4?@lVt5ULsi9)?92kye(&fH9nEgi2!>S)qX&bsP-U?j-R*+q5a<UuD1RTIsH09U{>H%FV=pgU5+S`p=6XluLR;uHErSuspFvsK|_"
        b"dgF4><Uc4l;Ra6|t*b8*eZ%KXB9la@cpf||PcSYlF^*V_B<dY0yB9~d`dE#f^?`@M^EJB2LGI@u3IxZ2lyfL#Mgygwo{*08tRVcJNQD)3Cs$zfa>YvHGk7uagI*NtN%-~mJS0g$%y(8V(5!5-H>znnb)E&}u#DBa9WXUes(0|d@7RbQcXJq=Dix+WYtTGL`3X)8-vVz($+<OxffJ8KKiEc`pHtxKqMTn#23UDVH}eAJ`4Ebe*L(9`-?qelFmnTGPS{G^+imxFj58$liznuIz#gBSBh!4jHZB!IxfNSS74r?1xb;!8Yitd3q@zQF#`oHDEbrTjoP<1Hv+Ai1D41ni7{7(V9CXuzj(C&kL!6^>?eH`ZN>OZqAc5(pfaZA&*O*H-x;Ry#ApjWpj%Ema1b4_A^wsI$5FvU`P@=eJqXj400YC(}`~7FAA2aFQFx45JRI#z*7sepgqNk8SzuKsa0kO0k2FWuy9i>DS"
        b"_Nh;x3I@Tykx)_Gkq|}9-vRTzws>43(Xq(mFhQ+;I*{d7DS4N%+Fq8?u?<m>vfs5PwL2=$fKmi=T_-BnXQ=mc8DQ5y{J|D+C2tdhtgo3r|2<50tkMDRt>A;gL+Y=_V*FP2qb@5(C}>i6k@?nK*|8cNQht2R-CP;aGjQ>Cf_XS+*&649r7%%NqLRrhS1^ME!c4`({?P{2|CaU70q57Yc{Cz400`o5R2(4~jbu_lSDaM2_}L63!qb&rgxPty{~j0sWWMc#uN*mIx85KjBH+jLEu|5G1+N01g-F0=9qY2+@%7x+IrDTXoZQ$lt>l26jy^+&b=2n6DD|5doX|ig1os-t(jn)?=wF+-y;Dn(KK=}*hmfTcR%4$foeJ^%gtSsBYVfny>H~*i|KK4lV-VJVsY47xWgzxd$Fh^>p=`{!qAZc`v2|Dq_r{bO5T8Ww#JmB0=d!2qM;sSjBKN@yDSyJ509=pDVDBgJ{t`?t"
        b"N%Bg5j#T_hs9Dwm(?B5h`c#iKt`S7<(Z=j!<MA=tdc0l&^O1vC1Q)5E4CU$!b(?7_hlr1}3fx}GuaL8r9mk)kpe)+p&90Bx67Ncj)Vj<PlXeIMLbj0sTx&U-Q|%5`Xis)>EM}i9^p7IcHNMg=vM1#ic~!{~Jz#X?Mn)^TZ`D|BIh*e-J?pDVT36gI6^kqsSu3Bc9%<3wWqWK}K5*WRd8W=W@1?`)=rFh3Q`T*#xaORnK;9uyRME8j-tg_A=MpDyGD)MhI@lTJPX6{Vm659sr=OU`U<K>|qmQ9La#~GJzt6{Kc30{?F#U~8tUrq^sJc*O3kU9M2_h{G<_5?6waI!9YGV?vb~5be_QR$`jVpyfz_0IR&8qG~Rl&KWr?@Je<=A<jlY~RCdY=xzzRjdO<mcY|(qlWQcVIlpW?`F?61xrT04PmtS_fd+v=1bB*LHv9+7~yeAqeHPv)nzuaTSt7!>)ORd0yY7+A*>J"
        b"zAV~sBN-9jb%tU>|Fz8fx4k)v<iLCZ+b&(8sVPimlJ0BH3D>^qbqdMx#OL6V5;Wq|q}av&I_sf5TE5gAm9kdiqhZz&FF5XM`vY5>zcsNlP5lVJ?#Gu=oaq5H*5&Y2h!wQ=CF67|PATfGd8)~8Q;X%%X)+DY6H0c*4U9&z9Mx}|vy25+`Va3Py!*+@MKF@)J3VuyZB8F!V@w`n5c(~P-JNr%n9CA#@v?>^dEwbx`=&SG5vYWPCrW#C>>MpsBkmG6v~Jtfc?87$qj`Y1<>|+?S@wZ)3>=1tukzY4*(uefPWkEP9r=Gy&EziqHUEU=3m)F%R}-x=S8O8R9Q_^sj0vh%ThhSM@Xd*kkzW&sWRvOHScH|G8|9|7;3ss+S=yGt6!nW^n9gTCE#Al&`fJ<b>YFlQR88V7W=!ME6Z(M>eW)?wZmP(vdUvQ1b9Y(XtCTO-;uVh{zSBfA=X|R^e<$c=E4I~Le_2PlrDy5f"
        b"V;_>f1Tek^wzIdL8Oi!HxKzqzO5eI=DaHGt6lALq9F$q0o!b>x3rR45;W6aSyJ1SjWm0^hhEXboEb6c^am42Wzxg`+tHOc)mnrcuES`XLh3f`n%s}$32t2~veW~^=+b7TAez)KbXdvyX0;6-IR;H2U{@-ua$f&Dy3kw<>^59oUN;Z@VJm0MD3O-!j^1c<VQ8E5fxi>XAGL2?lrN|tl{Mvo!v;7WR8py_i={%;lRlmuKQ4r%7yn%zBTQRo%Ns8!5X3d5@cjoJ+p<73vk(-w<$*bg&Xhphq9eBuF7>$XO0jaZo2U^aW?OSU13o0N4-IwkJ`HNrvldO+2%M>UnXJN|+NPmahkM%?iC&_+dev&45s@wtG#AbOjH4c<?t>bVSrzn9mAI{fnVVx^}4nVfGY{lsLobMy{Tb{$POA{+r(^8$$=Q+pG`u9>C?x7xH-w{2cAA;Iq>nh8}BY&qlI6z?Vnc|S~3N{9N3RP`6"
        b"!6;8|q0HA1A9tEd4jcnFrc6^SnKg{BISoU2hwBZJiauK&1*B;}*l`@}PKp&~pJ~VO)v5Hu`g|$p@LDcnB|Ln7WTjdBvwr?gV%bQ&4L>Rn)oT8KzIJN5hO&325Zg}7XeqoGa%jCmRD|?W(LWBpq~jN{Fz+I4PQ_T7=)V#ZJxS^&Ps243mJeJvT1o)PHTi3)!6wtxa^@ymuTuw^G+N3pG8+QyF=X?NT&?iyenBnHBWKA0Qg%&<q@h?>U;O<rq|<d<r=J&;V9BhLjj`vsOOM!TL0q5GR5TOezF<@l;qYE&Ko36n4$g_f2NWZPLMdi~n~Xj#L@Ulm#D66GqLg;c#i5U(_QOwW<c%e19|(ol9fvgQ0FAQzmamv-%kv<8KtBIM#fb+<5UV-K8jt{pBPc@Pg-h*iXs!0-olah)&KN@DuUAMoH`*&gt`sXnoLtmC1RpZ(ISpfj5ji2zXJG?pV<~H1q93v)od{?qqo0Hi"
        b"bspfzCmcQamgYC?q)EU7F)KfpND_XAj;ULIk-b%{Dg;RIvn{=eDNsGo#|xs^Xeqm?kD|BHxD2Zi)-IW<(cdHuL~B7uuOxUtxNRb)wNGQKFWD3(TqeHI=RmeM&((&`3+YTPcs?u^$Q2(Uewvh}gZaH!8Z`IUh?ghQQmYv`2mOsjzUNk+IH8D0cGceoj;H=L&JVQ?g%cp|kG_d{Z*~H|zv}ll$u!uVEh=9-g$f6V8j#)%9?veR42@96?_qAplfD747FW1^=4{RUnTA#FlZ+Tn%0D=iU5`35<c{JqWx!R>D=>oi7j7E8K0M`Ms2`uuqg@K}NXKpEH!2(b)6%j%Cc6x%QDm)cUBrjMY-Lug@1Rrm`{xQVd`f_|Ia2SN*uk}cUg}_pET}p-un{#u9q&U*TsRVU=N0jIopD*VWpOOr@e}Iw*jf6?huB^$W;?W6X2uua`@}+GF-?qW2w09NFlOd!(igi<6nU7i?~)^9"
        b"7N^mU9+U9WW!jPhe)mVtLO&4&eVxiUKx~D3<J@$4!csN8Mg05xKQ-uq^$>8Vt?13r3~&dFo_Ge`iC?%>&_{|9OC}jHKGe8wolB-59Z~EUV4MYo#B;O#4o9cEs@UY-)BcSdA#U{(*8khXa-?V5&58y#apfYXuoFFB8IHcQxShuHu&sw=`(re{6xi-#XgpS+jGu-7`NQmysR@Y}2Fs<5%vYv@Em`_r#$b~Z8*0s{o?%X*(7{WL!j4vg5uA8CnogVxN2X2D-7YOx^2pJ(XR2>eik~Adaj^6vQ2(Afz32~?0cMruR$D@AWJt3UBUuFR$<ru0U&-h${B@O8#+`oTD=(Bg4KXK6&VjLLNQPuw_y$P;%^I$8JKwO>IO&HbR*G%?$i!ZCwYG%&1J;9z-vWMna2TF_A0{*9JU@aFI4ZIQ9WcN+ip$Y5Nq>iJa}jY$RHhLSQ@8Ri@#qx+IUT{v2=71Ij3bc}bG#><bt=m3"
        b"!_>p6FUY#q*h;z+Q`VIoq^6fLf_I{_R4mOP;K>kVw<sDKm)PF%B@;l(+?6Z6_3nhhO4Cc^H*ejLq5Asa`*Vi7<FQCkOU8UTc|w^bSV21LiWfu_P2}d1De8WlG3UW!3>;8XHoO&V%x0Usxq^R>^;3zMTGJaMcz7Uk>IV76lU&yC`NuTd`B4;AU=IH^<t;fQ5pcLCRO*^FOfKJ<Sph2{pgiqS9wI7(Rhla&SZU457{xr3-&$I-M%d%&8p-s-xA`L=Oyd4TDY-OMrI{>w37qt#R4+`&OPk^tO0QEn6=nWikKY_$4t*C$_xdG)n`Y*}-bCTwq%TVhd8<ekJuWB&(c)=KzXmXRRwJT4d(cmeEJqJG%w;J9V$kn7H7NDXdwp!#Xkk$#!di|09V7v&nnl<Qjgl37*SnO+#@Sc(TeSQ2=}Cns@@<XXM$bZ{&|Hb!-N2AoN6U&V9y~-Y+v2&K%6p%L3o|JK$CZL`-35-8"
        b">hW8Ih{8gN|A~?v#No5){Nocmy1{*oJe3C}9wBp@9s+inLgD>$84)M?vg)jg=nLT^pX+5TcD2wpi;Mmo?R7@2F^=_~7heF0Yn3wdYwlM{?EJ?Qf0_^&F_B@L(+6HfB+pMyPhVqDhp0k7SD3lPC)SS5yFC%<Byd$MOs0-Jhp!appmdW@B#wG1S1kd_0jGD{L!`8Z*`zY}zLJ9Qw|85@qDNB?M_Mg{&MGw)GU<frlphHF%7Oe)Sh}Gx_bohct_#>vhWdeI2nyxHSlu|S=B5ZHcVW>&&2i!is=8(TZOo6F6xo#LNS<UQpyTYp@oBK!{nHTNp+|jrxcN6@q4@*tt6Pe$y7fRQ+iEYnz7}-#HfgsN@Eae6@kVEfjYaKBP-7e#a-7Zff5t1|;Tc`jz>$J|h$@fYtI-4*ZJ|Qd!#`mj4C2*{?gJxR$IKjv0KS66rr|=PujNQaAEFYyJRy?Cm;n7N`20L8?d*IdR=4?<"
        b"On=^i$;l7kLOBLP<au;Dt0}Sss=RIfO6W?pX@(wUusL0L+%eW)XLqt7dEa_EG8}SF%)4>ZP&aDMe4`}@te39s<Ob|YC}r#AOf(ILL7;%oPjav}q@5ozQAXAC#oRX{qL;yMXBV0Wf-1n)teEqFy+HfJWT8c>`!_+&83^}~9uk>GahHED0t&msv&zV+QQs~Nlbg}s@zdm@3>m*dz?h-5!O@}0e%ojXoTSz?PhBnZx+XE6xt`5j#$@E<$N0=#{w{(CADM6gBxzlk#@4L#X;L#P{yZ-9o@)wgCGv<K5bsDYw(jlT6)q<g8rV646B}6wg_5_xb;ox|pkCj#Zbnbw58!`bGa0zO5H@5RTIiqj?Bj>&lA)ftVsc`k@?wwVdivtI&U*xxmETs28FjJ3x#wfB`dps1?ZW|KuDk)|wwFUvY`f3hiy{fA-k<j559|^M8hA;fVEMVtgE5o)uy`{8Q;k`^&jWUSToL2!G=D6%"
        b"5iO(S_R2r8V-C|=xFvKvT{0{{!&8Aie#1(N#?0T*Yr29Zr^`!mBz3S#IwoFz`l8Hh9)B2j<Ju-X0UCd6CHA+{BG))!dVv4mBXc-!9+9*uY)k?Vtvi}P$ju?ggk-sizTBM^22&RK!A9=SPcU<boN_t~y8JZ#iBWDjHKQ<u!cM`C%nnZrP2~%4r?F+JrF3)KNL(Q3NDs#fCODjrK^~k%^`{S5YOU=~XlJ1BVzIKSvzG*%vf1M0!`h#*%^6-ahB#IodZh>UNgDHZ&cVnowmFW}LO&%*e3WzHtak3zxNcuz<!QDJ67f<)>_IZZN}Wee>l1fAZ}N`5R@#1WpuaoO{4Ac)>L8fC1H!BX1?-$1=E)nMXAsvyd6qp;;L8S|TM<Wf9LYyU;KeWl_WQE8)^G>|)F>hv62F?{o&(#e$I_~HkkbJwX-;jl@U5iL%7Q^#q&a%|-~}~C4`Kkh0PzgI<(ko?ppEbXwib=M&r`C4"
        b"ad${WDj&xv>5Rq2s<jJ!<+7>+@zmQQh>Jc}(N0LQX&F_2;xF0*{Ic6-qVX8eaG2}HV_D`pGb@Mu8R*S+1eeCyJMPm3yLR5bY|kM02s001Otkj#gnH6C)gA5^OKy*Mu<P$V<wXAN;^F}^9?^SO+R-O)#3oi#ef2~^q0137I(9(@21m`*R$d$KF=@o;1G@hu-h0>Euu&GgpL)#`IF(*{ejy`#lx9~uW4>9{q2+7BDsGD)xX<JZ1UBHQ;Tmgyydv!Nm&R%v-n>5;4g3`sMorKFA}fwe$8fax8LZkba?zP0lhJ=Q?E~WJT}U7Ec9BkT<tdYU9$??~_t59*?4ad?X-@lDi8nLw6XZLex}?BXV5I?YEe24aQvi&|JDLw18@QAda?F~_Ys60dPStjpaju{Zi2}cK4N`Ib=IB5nR$@ebj>Y5Jw(`c^pCdkJjYheXBc2s1&=jR0-%-#L-u9iTU6=e|<zf7V79!|U#5|q&"
        b"WEOa_7}m1XkZi~EHNHAGMQPXv?XqQ}Y@8IIoY1!C1@ENwZ37CKk3uFhMu6*akUMU>hURP$Kwer2nD^={0+|{25I&Y#*HwX*nIC3sJ4k#9O>AREy0W@6e{lJJ{0yg9>XM(iAI6h3QpjQp3y4EODfCUC&rkWwh(qK%f1sXSA?+qyl%7VSoGq^>UO4mDlmNO_2d!v<->~wCmT;$+0c-?}ooDH<A`D;F%($Aq;(q@A9lH(ZHQ!an-S})bbhU5iP!@h?&U-K;i3(3SGHr?YynmKYRm8<vlRsrhc~M`?l5EZ71ocb+x08FSD>&QQOwoLe+7pm7w=2i9y#7A^Rj&%S0*3z-pacL{o7$v01#ZDen>7s)Nzo5Wk!Kd;jgk}r)0n=^0%~AaV6l9uV@Q<Y#Vy-5MZ)3&w5y6Q@ZXIh{SdXuL(CmdcAcQd7|{r9JJ!gR69fH47r{_~Iy`^npw#Rea{9*szu8(^jV$z2;fc}h"
        b"hPAG2cIciw#3xwL^PpGjQf?9fzhR)eH>G33XT3%MG)jKp!@+|tfj#MjMdnfQ>Fs?+ZfpN`yj{pKHdxcN$(U&;@tiNOn9Q2z15zkvQ`nZsaVl(Ug(<goMy2%p<8=c^O=%Uq>y&7cGasYhpV#(Z*aF-9gweC2oiPB{JDz_@On<N5Hr?)WGi(|E(^35whyrJskP|d@u6qN#-F*_&veOp9q=sX$)thhlV(0Oejc;a%(ltL!+q-XQ=!Ywe*aY~-vSiG;X>!alh7qUW4xxh3<IR+4Go;QrII3x0Ygq@x0sSFHz2-!+1!EZ!aQiO^^NI@p)O9AzPv}SLKdo(H_-@;p1j7^O%p+<Af+x7W;(K8$h;<5>n6+aHC|_*4`hG_`%4~K!P<HvK8b{z-k<Lj2zsd?tjNKK1vd;fkX0fk)$&yaKRlwqU)glVLRC<-AoRZZ+cv)({uwlsiM{HEJ_b8eKy1R<3Ju8V+M1W7LUg|?O"
        b"c=e+|JTqSdPfJc-6fxyb2*qh-y9yf>ohvvQV}2C(Uw&v*Y9UO-P>*lM@by5VW~~~h$avA}kStGC=~)?cOB3p@+^fO@k;1^(ipI{f5_{DyRvxIi+~7wD_$0eb0;Q!HNH<%cUI(CQ=7dKkwhQveL!5D$b12LxG2F<snq1j7At2k=4sG+J8*1|{s#B{-!;+(aDSqtoJKSTx)N@f>-F;0)Qo=_L9LxvT-!d}hFv(`ygrb$o`&YvYFN})(cX8Q}G9gjSR)Ij_0Ftxh%zK1gAj=@CK&8RW%77-LwShUj=tYNpD}q4#(k*18IB-baIL`C!%?w|d%4={a)gO7|>>JHWQ~kC--m8?7{<raEBmQ8>m&8vdUh2vaJLa0|?|mA*df?jz4&T}R2}L)8s+SBxjmf`SOg4?)NM-xY3r^%Bd?gEi@gqMfSUltpm82UMdOPrw?#WEPXe@aMjr8lQclVX?Ob7NtW^~fvY$JsLWFw92"
        b"jgrZ$LiLFSJ`(otx#pf|OLb&kU5Mc*?)5i_eSdzFCOwfeq#M{TnLvY7jY;-xx$m#D$@W5$c(1sA&LnG;bUEl0wx4Gv<JtAYshHSwkM%MiJ84HBvkswPU46NCiasuL;*B;!gh+@*GqX?JFJg?@!{}HW`uUph${4QVLE^o506IxyF3JEP?hFuD`_Fd9Ti?kmrNJ?luKi#WY5_^?_C%a!XrQR^HNp6w7Xw)oohw{I_3`ma!||;IgH@DBECu1JxlcBD6!{1mIAwtE#@!Z+3|)RQC<MH5l%+PS5u;fwJH>&S=r{OPCFN$*P31y{!tTl#oX_>0$W@hx#AMsZo>wo_@b`WO_LIVjO$PvR{ju|u95lp99p+VaGC`?dka%`{L{SKQ6`eqaQ+Ja(okIGBCa{WqsUAmW?E_?KB(7Yh@=W9U`;mLu2fpCcD&gcAai}qj6}IjI@_FYERsLq_c4D-1UPa~@3r)d!Ot_=rG^ubG"
        b"FwyD>MkHycO?L)>tT_XIol7I%RL)A_5=v&a-@xZzOB7MOGGL+=P{{mHYR6J)^Ae@nD>Rx2F{{@!;DF2E6z7X@s)NxaS|LhJG5?pZL|sP0qqZyYAlJCFlcNI(i4n$bhEvB99wNky%OA82z}w0r&(fPvMaD~~8|8ykfqJW=QR{1y3RNC-<aB2{=zqEwt7pVz4$7*KUMkUOj)(?;;Y7jl4<>$#TG^#=_kr-5efhZPULt@liNH9Prc^Jh`<s0kmvK1&0@M5s1yN(2WyHcdQY{-}J^nxeprE8fPh;|*Gs$K3Vxm19cMw-*ADU12at1(UD7lGqmW*lS-gu_ag8i1m%;w@4TJ=P^?++t9i1XSm^0&<ukeq3i0o{dxEv3U@m+>FC$=$ID%z=hZE@g)vH`vwT>WV}&-G#j`&B6dvZM(a7N|h-sYdl?U-Cg@>#yn$kDvVaGJyIbIvA;%ep@E!K4FbI{lN~|-zcS0qaPyY^"
        b"#?bYOxC1Te!=c<{{C0QkIE)r4rQH)?L2#CeaIseZV$>s?Lj~6LW<wKy{m%cxqj4k>;q-gKX>?+~3OA?~k#u6t6CAa6_7)?w<?4Q$Uo1-;w^<Z_Rxd1qum>Z)QkC3LjU<VRd@nt^oLX;CzcE-eGzd<yt4x|POinJB@%GO0t+ml3+bPsWBTI9OtLeMOAsDfC_1FD_a*VqQOF3-Pm+2=Vg`y9vt1ThiY}D;8^(3``WWXiWGR?P)n-2=%kxtU!8`P}!{t@h4`GPeL66R5$D5y!BFF#_1Sbei)=w>qn)A>8`CW#xR?+s=PJX6*&Zd^=k&h&IPXxZ%`&@|`$H-5MZ3{I8#Z9|Jcmtp*|q}9&u3){W{C;&3{&|MM$$}6~{9~JR8g%Lc_C^Jo@ySC4_7(c6MJH~oqv!>N$u0TcG1^)a1j4#Fe*x!T9R=DXIOGF3VNk;)exxkwm{+4wW1EaI=HFAUZrCI3Ur;5Zb=p{{B"
        b"tm;m-b{@D>H*s?S(X4s2^tVWZiOOx0xoYoTT3KtiXJQ68+@07`%1oKr(Ggn|F4CEeEgbEzP=YK_9ar4TehBvRB?#{f8i}Z=9W>~Coq~MgXC8|ELs)z6@)|}8E=Ou~NSoDm>_Wxf=U{f95Y08R>RVX@tLm&7cDAF`7%@R;LIu`PcSVhc5)<;ckj_-9&Js~E@|%N;o9qi51$)N)$ITYF>}I^6)>8N9Lf%k`*}%e&`EV#Nj~VVZbERI=d+dpuwnVaO?Jp}5N?1M$E1t#Q#h=n0SkpdpDNnNftFyWqTh_|`-EAt5#<s$P58YgIh9+}6iyJLQrNGBW-khkSCxug8JOm=LF6PeCId)(-m9>3fZ>~}{0pFI}07|l}HaNCRd;Qhsr!eqHj~R#+&HXdJ>=UN6M@MjoPD9*$o?bW}1i4;nQ-bk=g<jc4M($ql3{e+RX6$7;>H4hTfQ2y!7it3MB(T@7lcoi>{;$gR<dxMU"
        b"6MuK?4Ca@zh8LosTuj)l%nL69F@NBfAHpCARfLp=-RY`5z=+~2+Nf-^rAvk{G&jy*o<3;IFU3UYlD`e*b*{?91djZxsjWRp(FgH(k*fg^fw6={k^(1f;g&2lEYQXu|AgPMO-A^us+so!6|?SKtEo*}S<dTqGH6GHNPACc;ug8tPwnpSvBYcU0+dE(qbA)m1Kp2$SOr<v&zBMxiNeZ^J~5+Oz79!&Uj)yc+1_`j_^>(H7=tmFfl5c^ddC5q7_0J*vUAb*YzW>`;EbpsPzN{X<FQL;;7Q%Bw!9GK6K1$)EmT?!<*|4(EY&cfT-fKH->-b62#=6(=z%=9e3^lSF$H8hD`7@-Tvyi&Ka~F`C_#JJ34VLB83F3$Ei^nn5xSu1=4Ma6kou7ZVj0V=Z<`43v`y@D%hB&-)%7e_<&UF)8d?^GCETlFyZDt~%W?;niFQmN*GD4$K&Chq^~QLfzGg{&IWp?i%(TRz?>`w*"
        b"Ookg?&jc$NeK-H98!%<XZZZB?TTb6Odb0_@eKlVcy_UP_W%ls2tPadb1`2{nNW6GtY?lV-C~k&AEo~3zU;3C+2{)9L?V7eRy4G8>2k#1PO7)vB^s<i4rEKHmOaX8~M5I1zT<;<eEsAr-BN@BEAk<INI`<fhMGjUOp{Lm@evMN9FmUiB*hbXG%jAbS4mumc^sh-hsBsPf3fY*xm`VV`&8bNP3s~jP;HFNv9v5V=vn(#!D_^Ar)w(F3IsHH%4{ZbxV+7Pj&y0XMl2><};rixZW_Ha=!xC`&%z)ie2EPOYcWX2roB<df6MzJ6$<@f>zu)#blG_-<e*DJTI_FdEfEhcWqb)VPjFJ3tb8_UsV{NU)m97~9gN6jMu=s$ojn+IUNX-d!Uey08up#8L{Ey0o!C|Knt+quu$yrL(k#{cyX};OzE==VvtNi7lPL<_YPVxM^fr-ZN6(w|-Dm~2%Fz=Jp8VJr5wtLay^G*<M"
        b"UZ=nrIsy-MNE8(T`bM1F1R<OCh@4x}_!z077;{dVpc9as%K;=_pb<G@KR8Bbq=1kckKb1h;D?UQWx#mPGFVEZL@wLC_y1wiskDQ=rStkK))1Kbx>~tmnr~G&YW((Vl+}d8L?h*g`B6kEX;;m!ydRB$DtzA8R}Q2&%QzbKk^u2jgy@Kl2FeO6b(OO~L3zJotrTXKScSPNKu@koS^dJXRy;p<oIq$P$9fM>(hucE_?dxre|M_-V#!ZC!Ovl=q{A7oD1knDI0GrKOfo(oKL%Z`qbr8E$Lxsl`@l8T@8T}aZ%%NMphy2BQ(mBx8u3Zyikxc;+RW>^Ol+Rx=~AWOT5st(iH8t}6j4rfT4#l4Y$}|YLaX%Yb~{I7<9BSo9M}-^tokcsjiy~ppid2LGdhJ^%~{`1O;^g$V%$e73t<-LTC~WyTf>KyPg_mFeT~GhJxtkozl>rij!(5l@h4)|x?4B`uo19aFr(Q1%r=;d"
        b";E@$94IIRH0PeajjIGixVF?L#sxs6uuNu&lE96G|4ZEDkxIUAfIPReMDix^wxNI{I69g|L)T-Dem~~iw87t-9N~Ll3?d!y0u6WvWdiAr~#ccylNWJ0W^?ni`c$YMnrbiPp;??Jqwq)?qH)2SMJx}z1yS-}^lo%xcMZU*Q3Gj(UAEZ%<l)rCX&vAi_AwVb(MEL)~JVm&=x9E7$P(@s|Ol8v}V3FZbM)NZ8C%Y7M8R!ki&?)lsh1;<6%@+yR*JyJICMmbW7^<r7+CQ|zn?0l5>e1m7XL=~%o@MJGbk|^3S-%651c2<4tUGw`bT=y5urc1~Jb=V?I#yd9F6F8q>63U`_oH1GPRV;U*tE8df9H*7&U2zMoXsQ`36VN_Mzpm{#;ThufObMp>gNOwYft1Fyw^I-mYlJ#(3}@N;~F!Qm1W>?DxefLxUm38;Z|7x00000J+fPe?9Pt<00G`mm7W3sr+`<SvBYQl0ssI2"
        b"00dcD"
    ),
    'J': (
        b"{Wp48S^xk9=GL@E0stWa761SMbT8$j;Exm?B3%Fio={cm(FH#zz`S!B(LGCZxmr^5ztykj<`c|cNJvEA<qy=}b>pBW{%O~=c<dF)s3%2|wMVuVFWr$~xA9iBxv5AwQmhMFg$v~*R5FCNtREt+z2$L9Rs#i1US0-yvKJBui09h)XUzK$O*oSB5cJ!}a-fT1qnvOeu<|sp3M{%VnvrPHMXpj)kgUe(cy}%=o0qY3_e^M0u#GJ%$H0LCvCEt5eCWglx`#AUU<S>||D4;eP93J2^ZPjGSo*YSK{(SMb`?)z9jq68;Do#p&Tq_#DSp46OKk|Rkb-?Z9PP)5RRgkLAqe&nXbT6&w3+zvBi}VkeEW}%-=Ag#>{<M}fuHxratsYf6)8&IE|ml*bQwLdB)Nf*jFne;xTxKu70)uc%Urw-w8tXOchE=n&=Eq_yq2chCzoK${`%;b()wox89y?L!!>&Jf3tiWY~fIz*5;hU"
        b"&RRTnNd<lIpzuuZogx%kYy|7%=<Y||NmQx%cPVO8Rt27A?xr6sTnjA5zsBy~(g|Q76Qs%;YR{d^O?rHO`OYA7BKqxd>2TVj1cN^Q0G&Vd2mKMqvly)f8-syQdhZ)qjlL0cJ}+cjP$pn;=9b(qgE5G`EekXH2g0l=X-+<OIT-EkA;2W?9Db*7Cs$&7;Nn~j4ZSkTzo6lDst?$v77TwUG8VAZL`II*sl-oAnR5T$O`-)c-JJF3n@DnB`w|0`kh=17abEv*nfSUoSrSn3>V9qnEm)rP+WM7v?7%kCJj*d}?u#8N91m;)LX1)I8TsXHLPE6A)R)`10dl2mY5HkR*zreDPZceI)vAk4c1v!0txe@7h`bL3p27w`3WW9eJ5IK)rcgR>uctB}v;*x+pHzF7IdMHh+s>#^5;?PMiCNVUn;q^<2e#?U)6NzJ9(RwD8fhXdNtzns3P=wyEK}UFU=*?A|LO#V*@2MoTB$7&"
        b"l<L2_>RU`TJJ5%)Y{?b)AJh7o!aO^wLMK1&-{MLKx|39AkI~XF72Us%c$X~7{e`4!ql`os(l$%?0*9A|F0OfM`PENuO5yvU<JfS-0u9k`VZgq<=p`{X<4L1Xnd_EaI;z@mRpya?$4Pk)Tg`h>ag|sZXaQhX`<Lc(40J~KIjQ#%8=eYc`FXcbVp9lAy~f6IIzF@=*}~hhc7|gf0Qf*??w1LQIUDfn5B4EcDOq@p?lJ)k5M}F{c*WrB>H%}=kldM%8Qw{cCnCdnIVowRXigJ8%s}Yw3)BqUkA}~@!V<R!OZi<gOq_S9pMv6_iI#<PotU06-(CRj+Db@bthhQwCa*Ac9jFCkCy<NVjEX8nnGBgbmzn*C;k?P+77SJ(p;#o&*-xDFnljWUr@)}Ztw$=e_$88Ms-6k?3-SbX_AFpV-m`hFC|8=z*i1n~!$R~7zx=gPhfUeAz+0K+lotO?)~Jb?IIEpzriB(EN`w=t"
        b"XNRq`B@yQ{T#6OS87ZC20~8K9lAs9y`*@-}@l@WHogcjPo#hk6<$s>pzoA76nXD54GR-R#T$<U>`pq+)WEWs9tNgPOxFT44K%{AcZg#F0fPCzlXyfSW+M5fS@HG2lg@2WDxa*f@9S)(^`0k`^F3T#txim(#%=T_AP9R-HHZH-R=>gwzsH?hKh%2^r{P;du5UEW^zkVSgebqtnI`xGL%#%|H?$D19C5M{5SNsvuZ0pzf85|YU$^?GM;7~P<$7grH$G3Be(6{gv8MJA;s^s_Y>IYuy;*XUfoyE-W%NfRaRHN0DoeVHv(w{v4f_nX+L@(wTKwQP!D4oHMjKQhO0gi-AWbPavv_jSxF-23|+`qOBzRB+gWy{-sC?YnH6Ty$0WsJEFXGWiv0mFJ|G;&bO{85ub_PNa1&JBw^mt$ee-3M5`N8fG~B;F~?+!+55`|T=R4dwMyS7#KFPxz#yva@O$WS0WtH2|^~WWr)b"
        b"yL%4O)c&P*=WfCtAX2i~@R;AxvU5rL`8NAM*WWEFC@gMlLbV49#tJ3+We2ksKDNclYXlp{YaYD@PCVXa7SrLJ9}cF30ERXck|)c?v>I9=2;Ccg?kS=0itv9oGbb4KmzbU<Mx|-wpGnBLHd5Hb#lUbPm8m9l3a`-$q?Y$b<yY;@<rU|Bc}Dg^D6-!W+Av>yK5WsvGU(hIscP%bnubbSmlG|bSN0r<ACO(Hr`|m+Auk7w4ANjiJ0zB2y=?p_gj><KT>5n_qmx*_iOq5<tbB39z9RImT`U6Iz*q-&45XKpx%SJQ*gpJ1T?)LL2+kDqqGhEg%_}v;zzu{4QV~2>&%%Il@C-kl<5X}8w%DmJnIvb=E}=Qe4rXf9(j;5+iZ@w&{v><fsatFqYXtVW9LS;a(lysh@3OG(A)h4aOfeW-<&hqslds{**tiI+di#?X0DXyUae3rq4bD@AR|S^;0j5F*+!~S!+FQvn<VhRZ"
        b"?3EhZp#9+)qbjVCWb7ZhU|@DTR*Yjr{UJ;sG65a7#doL`>M3()D#B0_|M-;*l-^#-mvWLI4(@HSE!Q5PTRD6A;-UW^np01@r8a!n@@wqc`IKOT94;k6(Dsw$S$r7^jr}@N%4t}xONJ-pBeW4DZ=g&cXeD-xB%}SIX}99+nZ*0|?QVIB?aE)=8Z42&wDxh28xt~9Bs?C_{F4i7l=VkfcQSUk)Skk>W;^TGNTPYkkc3@ZNmo%D#pMdD*a4BiwByt8hItl#s<jl|2cVbxb=;8trbp!fz%p4`+^lMXZi=YQ{WkFEs;~sGmlTdOU=Z<VM)8*`|8Yx}nBlM+wSGnWU9s$5hP}R|K*bJ0NeEbTtF4ko3|Fm#a@HYW1%1)IM2u+328vzY#|vJC*ePJ<ukh)|(vDP<0BNIlchnBjV)@S3!)&Vey9C#%hg(WLNIEV`gRZj>;VOM(ph26g{*WipoJ*oLJIu;*c0{C#U63Ex"
        b"my%6k1B~<o=G{CyLdWAVw91%;+Yc-vQu&3<#4^t|AG<I`mK`$KwQ3Aarm~0R6hq5eg#zoqnKr)988mT;M_1z?3oRVRbFHp;Rl@tX6wGOQ=~3jk1V|Svc#QC`u+!6~Tm64!v8%GW%jYe}4v&4h`bQkbIMJVBC2R!hEpBN7Rh{SQbV8aQn7(C@Hy#nRy31ns$t>99ijy65;;ym2Ih?1vpmQGZ$FIsdA1zTrXtGnFoXAIXHq@QgFLS4zda{PeM@?kI;a@=UFa(bT_&AE(I<<jqC!d>9bq0oZ#Mv)`RY-JOr9Rv#^V*ZNuynZ^+nQ9o)WfBq3#CMu<rujl6K23@x51;X2%l_{ur^smH|B{YMd!N#KVF9>d3|VK43D1tYksxxGL7DItcHc<x=?`0J9k@G=`rEkW#tE7xd3_O!8$ywna~d<lAM(nvyZotfJ*m9J32sFgCi|GY0z1{%x!bo_pa~f7ABAlt|=(n%E(4^"
        b"Ri{){lf4GVR#v}ED8A+CvJ~nB*A+uE*R-=KFObJp$A)`cRC+lmeKGN&Bl_C;Q5VA%S*gvL-;oI1c%jCi?Fzq1aCsMJ)mzo7`4Ddb#EMAt%XYE2?c=c1;EtDdsmevi;w3V+|64pX7rxsT>97vZg*GNw>}jXhV3VfVN@Kn$5Z*>qJK`shv4j9!_IA>K3oHw5bhjDwWK^K?QdaXn=sqh7`^mQxr0W59601QF*o&0!kfVXC!^Bhhs&Vh9?Zk?|Wm5M82p(P-n7)$k?JJ4Lh2R}r;fmwgFV*B!dFrY!5IVKkCwn@uVN9<084lrl7>go-xu4wWS`KF5Ft;G<nn|DwqeX?~N_AzpWUgodovy*m>+lggNSH-jL*SW`<0wudU&*D{oI=>R8v-H}QnOjHuHQw30|n_|_8TvQZb?<k6!<=Kbo-n&j)_%Y64i2VWVeuF&zQB(cx7)SeNKj8u-k(YiSORv-AX%6`zOHdrJ~CU"
        b"aN1~cT|-}432R~HQX;`%=|5Hlie<cP*I!Tain4?}J7g366n0I{BVCxc&yxF1_qBZt1om(COBxMPBRjts)<z}=>bWcB53pR_H<+W>3Jf*B*asjOQrflk^hci7v*j$|h)q=Hv^A<oZOMIt57vx>)#Kxzf<rE>ekL_6I>d0<Uw!0jVoxxGrg<RF`0=rMLSKlu*+#ef)XIxw969=UDfsk%?4s_qI7ZbGm9?1IzV_ZeiBh_8`E)#?-q}!!d+H^7n4wV+M&R)4M4GZvhnDOm(mF<wPXU04h=p{n-6HPeO&=RvWHi5&<RiK?<o?4LO=C-g{-E1h#4I`hY_|B9<y1m;TDd6meSW-0mPurQ346Le&cQkU8E!8@HxditFz?6q_?@HZ2x006ouwmR`UHx#YFtj}Vj-xG(APLgZm9W_6bK|jML>?7uxO??n`O3gOY^2iJc^3T!dFuJ<fwf~UN&iDL;|!buT<E|yJBCX8<FgF"
        b"8EWFwHqIL5spzfNASLu|R*PDuz^b{fBUuosvA^G%O>)|CPA+#EGj^FcmV~jbrY!NP?L5~0n^<F9(;l(Sjo#*AINK>sKL56aIii@LX|1|QAx20(?oKC(K>^e{sm=f%KYqhEKdJbMa5#5hX*!n@ayg)aL0Q)MwW-62Uy^)&?f4EKdSd&23M6#La1jv+VPmlMxLP84HI=INrmFp;z0T7G(qp?qy+p#1_&^st6@)^22P1)A<es&KLSfeiq~jAU;CXroH`AMDO&r5jiCYpl?FrmF9rbyOcN_auk3$qfe7h!T(oQsoH1Yq|?pc@z{nK+5ql`?SZM-TcemNAS;R{sgO*I8sD$l_3Q%QKWKWGo#yf~ZLDi1_azX^>$_0f;a{z@-N_PFFZ-guXBlyc^8fKDn3A87U++415g;R~Prdy2T9h;;WVf~><>=fnX^s&hMgumlZ7$c&SywkX|w-w}^G9dQ~)O6eBw+4-GS8^F87"
        b"VTQe&Uw@OGTm{%xFbi^;KEC!D2g%2m6ZYAY96y60<!gDjCGVOsC3YBST3X=W6}}ro+M$@alJjt;%?!-#4sH3tRys>)h|oDB2EVqfCW$#-X#ffFVmM|a__+gR%-J1AA|7aM2w~%`AnPJ?v3!iCxlFdnp!d~dnK4-YexOeo+oaX@g_$Kp#K1%jzG*apxBc|DipOqdjNSXk<icI2B{#b~dW1=WRiZwCkXz!7XoB`XeU|0yV`hyvvkb<u!HWhZ21BCO%N|#XzKhg@CIO48BsCLt3__!s4aFC!IH5TBFoVoh?Jx2<JcP3Uw8%<+AI6?KAd=t|<L$fI(s4aFe_T(Gh^$h0W2M!V&(NUF;1}xAq(}yJHRBI<;d5nH_;-%Hu_^$q0Cj-UQ^&?zYFZs+szgDG5UMOp`LMQwZ)0<%A&qb>%2j+r$iQIa*!^w|i4(tXsbYGuuq2Es`gD-evh@#Gs>F!g<OoCE<S~4hftOar"
        b"5wXY({*>KT*VPWpJ)7|xPyXY$Pc)Xz1QV)6ydp8O#>1zJ6NuRV6?Bl=c5J2#+L}tl6RGrX2mND$wAQH=WA7aLa^<iy+L&6ePvU4QR(m-c6*F4nJESIb-5{~(&xWI|W?am_7hY`MB_?qLeb*+aRL$FaAuxT<^(!fNhoydkTPHstM~o>!<A2t?f588vAiex$mMzQY$`9X#FdjwrIgy6z)qDMFC4ZC4&B2<`0C@0JQzK~ZzKZ3sAMS2=J=il(GFS>MUwq~dJ-<{EIOC2(Hx+vCofusWdWc=m)A66cwkV>Sh(nHr251pcXRE|pwu<<uePk_%neY2j#%J+fYW>ets~Rlw58$ds+mbBBNB5>n?I0R2L(mo&JK2&L@6Bv9GhlNZSqQLnrxc`o>2|(UL-;&SWU{AfAS(8`SYd#+6a_!md032IIzXdF+ffc?F5R5ozyOB{4k1J^1yrjkT0imhv{?KdzWR-CR2&0WPeITA"
        b"M&4$X^frX5bjjy(7aA|(g*30QgRi7e29E-uNwH$CA(5}FvbtWRxXAMke5jL?V<gqHx2M#y;K+DQwaKj)%x1#G?eW;7{+<PP5NR)#st+8<Pl&EY=I`C4L;7ZCZk9-d0mtnAZq)xA$WPr&sP|v-Y#@2IQWZ!ryC-65*vq+vhy*@EbsUiLt_!ZbO^gyGpZ6ax+&ev#wR-01hdN<2;sd|`Z=IgIzXMnCSc4^`&QskS$blU`UWwp#mX-YKXuHpN+%X<{kC;*a(5qx1TzkN_Cwe}(DwD+|mAXXNNCm|gaTY&aDXjo)cK@yx4SYsYS&7F)Qrud=6K&E$uhX>@<%+eV$91*Q6up1=Ko-l}#IxT~BcR*`5NEY3yg{6oi7q*tECd9z(m3_sA*;`#3)yl%9s-!UqkgttCc>o!5CdC@E^u1gKYP2@`NaMchJrUj;gFipC@uxKb0xV4&cltHvDS4NQeL!BpfRn9?!zYR$)NA*"
        b"%HvJsCZs+u?B6exd|Lx?I-Lk*RP<DrSKteQ{6)vg4cMZ2Eg<NuJB(5DO<-5V=TtXsFfl^C4R+D$sf>1d&N!Ry=6`H;&jb*gxLsgb!A`w-l*oI3++yHAS*vI0ZK(%L7D;zzK^?TNU~D`8n?>-}gp;u!Fr)ZEW0%YUurSZFl~SHa_pr)QRQAjRrz`A{I2`g4kojw-m}<*436YMtiuwNAbMUq2H)DQyCRU)05w}GSDx5-S&4i%Mt#=*vw!Fmrk<K+k9a+Bq<bLp2dx9Tri@09h@Tii>C6wh#utgnia`VB&7!IDfNs!h^Qkd<z2VsU_8?MiC&<GK4$4PhC+jIv0>h1Ab917TT{jtH^@{a#W9cWEN2uE*-VG*(?I#fq+#X!dK0EE@8IXuR@eOw@|iLSKI63h$MQ-UVCGKCrXQXK6KvPPXdEL5c-YHR_<iUjbX4y7X8epkV@V*pUiW#olNq6=jgnl-QmXtNWI!oWR7"
        b"NxCZ35;e?|!N+shs`Cm*&i5jf$N)?&azaKDq@LTV!eEbBb*IRl8!|`62VhBEza-kQ8F%bBsJ7;57#WlBr18=*B9sewr13i~xMw~n`p)^bf+ufQq}hm&yR6)3o4}Ns7JANz$f?EiV=d#(mdf+Bg8UUBlQt-Kxdv~Z6LWA&Zm9ACknV}$f_V|A&kKD9gcoJunvve#MxaraH=9nk3)ujb@gu+&e7#iFmqHNE;fF#=c}n7KmLs0HuL6iZY8{B;DvB-@_V8*a4r(EGNIHogOTJye)oI~FaYYDzak}cNg=fR-x^dowRMV?g6WH`|$P_7MM8oKg`HTX)YKMM&9gBfb;9NJfz&97AcrvUDLp>RjKIQ-~+IHEYg|H_`Eeg<$x=62Gvze8w1VyCrrcz7xHo0|yH8z<3aP41HXL3<j9ZcyfU#W-1l?6gumew6)RNM+B@y2NUacjF&37-jUiN?qS?PIw-O8@tOeK-*BxE?_7"
        b"4FRB{_5d{QD`x#h+2b>HL1r_GZO^Jm@o$FAx?hJf>QqWin6YJu@N_Z%<q_`y0`XiHMNxqj4ba*(sC*&2m|i(lT8C5l1T<w4c~t-nJBR;^QV0+N7j9$w?{(7}Z1e5Pd)18>*6<eS7o<D`*U*}6qs8zf-V~yQ&0ZXiG$Rtf_VD?61;L~eFq^gP)#TJSm45M>lQyv$MmVcszmoTbVI@^*5y-PgY1sz5#sycb{+p;g#14D8EUMGO;R5hVHkTB0CiYEPC-c|3-dj~HK2t9WPOwA~(~vDmwwBW|7RpT0I{z;rXCGmnK(fa|_lT-x3}Fx*iZYdA^!G1m*~82=b(>^pm?Ls$<XUrT8-w%E&mmyhrOPO~gjCazSt=B%VtK`$T5h?<l8$a8bWDZou8nIcR?3atrD?a3v~IM4iNUU>W(0uHc<09eKxp?1-II8awGBVo@LVBFwU@>;2dFktN7y$>;V)!HBPjQPBw&B_n?Gip"
        b"<|Cy`h&P$f)#r8wc6yWzeiIVbThcKg+sLnChG>A}z3ds*UG=ZH+zjEomZaClHd4Y5gUj)kXKGMvcC)GX7|dW$zn%g9_-xES<MdA4!*9GLovb=;DL0k|{eT=wjBi%b*yYoBd^=g};Pc6ax$fV^$cc1FeoRmO?O<|}Gg3->ABq*_S7hJD7w7%c(L&sF;!ictrv{<9A8qc)2gr#@TR{tBNr42%w(roI$6sDIGd~Y>d@qDj5Le_`>90dG8T|X~l^V=6qS`en)g^P9h#Zg;@VPOIX=^9u>vL*eF+v?O3`h*+dShp`r7||eFFC*9=X__ChhYq&-hj8l7gJAa<0-_({7e*otWChqfA>}tFr~uOata%yeJLE<PcB=*)R#T!JX*7FuB~^w=kFs~q(3CAS9WZ^!t^(-XXgvn-&ZA6A*6xHVtE|A2JH)^44?44SkQSu40ncmHLMzh3yh$c8+T{FN9rpn;k&?(t2{)EXzfkY"
        b"hrYgt43fhA@q_ODj!RujY}R)5l%Z3`E6=1k-k!n|9E49fIZZNb0T%XkvS@uIHykupC($37^NND>b;lTy!CeLlf);H!w4QG{wS|g<_9Z#T9}fU4`q4C(dk{7{9)<e3N5Caf%?+houcsF`Tn?j%6n;Gh@$PJ9^ty(UJ$Il54iay<$Y1)R#Y(IXbqKY?&|KWrOxBA0@@~_31$1bH$q#yQB3w}UYE$IBsZ}j6c#8H9b*<jlKK0^%{bYPqWb4wF^!ej>9`kHx$Fo4ewLZ0<b@*waZs>aknh86w_A<Asw$ay8?UDV!(9ajftnh5t-QxR<cc=U)*)7TdkZc4V$SYp^P<li|U3XM?TiqB;wCxNa7BBkx{$vZ~-hxWa*GZ88I_f*A9JJ5>BTvY!Y@Im5(<FBPbe8iB0ijuUWTZPnR-fTneZD8PYJjL-kC;^Q@R)vZndUXxL$oZ}hPG*5c=P?dgcMs*nf47HEsa9iVD&%8"
        b"ZwB-pswevH;Pq1{3RixC;s3x|ejR*X4Li>Dp`OeF-vhx@87x3yr)^{TKM=1;VQkTSx9%Y*Vgq$MhS+cB(G`Ho^Tzkgve`NxwBzrLok;{F`#+qXKwyZ7e*@kU3A8v;MSzQhT(bpterb5*y!&j@F3zH8W|mlMcD+KVRuNs<)KW`>_|ki;nWh(3(U4pKwlR4x0np`T&bN~RtSWx$N@mQ>qwrQA8rL*D@1Gd$9d?iqavvUD{<eC$JFBLOko;iA>(8I-h$XV2OZ-W-QOT+8j)*SbNERlS8K{YnsCZkY*bhZkYVx)lB<-wl<tjGet{-=lVna9?0b0uB+p8uweGj_2JQ+S3;({PBFW%r`r2)Ru4ZI=oR&v6zdX&GbfNd+9#M43pzOIeQz;ThoHIcjnmY+o=;|<#cvR%zKB$mRJMLbL&3v_dp?c%IEOWS(?S?Df_tT6rCCPZ6XA5IBwoD+f9WzjcrT~7%Kg^b?nk3+aU"
        b"A-A0nbCscK@KTQ%M|`xmMlEpon0wcB$0q(?6<huzI?zXg(IRDP@kmdHd7t5~`g;aO!|FVuB7VvbP1Y_ZnbXh1tG79!{mJeZLF|$D=UZ#-s#<t07d}^}YsbO0hs5TX@HnL#KX1wXXb~t8V!V-j+FM60Z`>8T3ky8{(%_j~x0$xV0%ithb)Se$WbKu?5B;27Hv=apsMhF5ijINcgV4?NNKKn3iFD|p4?#xPbF3$_rz4MyM~#;700000X?Uh-SBo6W00F)_m7W3s5#S+5vBYQl0ssI200dcD"
    ),
    'K': (
        b"{Wp48S^xk9=GL@E0stWa761SMbT8$j;Exm+MqK~`h!po+|EtBv>K61Wi|#dJ-<Tg6JEmlUG5siS0W!=b?F=zwT+}ZzKl==>*VNr)sorb!#Bc=g<AB@$Ta~`>7ZPZssr`*KCPCI_Txn25Ii(D*`M-2@&jH~>J>O!-jq<(6{&1K5K_2%V7(;K>n0;G<OLos#z1LER0|W}P>)x?_v=+ngD*(&8bJ{0QmPBL~D19|NH*kI1LABS8-K#-=6i(~GdD=LRe>+<RI1EjEDU4anhm|Icw=L?@*>qa(1f|D&Ygg|wfSoDrmJIk=rGFanh`%%e#3FMM)3<E))TBrL%_q_CuGcU^JtF8DCWgadyvjjc7IpnbuRGVztdnfRPaCcjDeOmbnk6?H%Qd(p2r&TT)`|?N7qXyQWoX|@=Ci}}8mF=hV6j_MV9gMy2!KT(aZAbjQZB<LTW|A#U~UX&X+=O5h#8hPlZgq$>a5eKtD2jl"
        b"=!fa2KzXl~GvXE!^z?krFcolsqLE90li}flTOAnl#ny{m>@sTNzsB{6>9$m+oj5rjQ$5GrYCzWpA+^VTC%M!i*)rBeBKlj*ssxl8h!DjKrw-X&>gpZD*0uX+DC6p|9Xmml0EyvvbCI52Fz5L3`kQ4#AigCm!y?jCZ}{{u8#h?D&(gWEM9HP?1)2-+<SYfnUsB#C9>)6DH4NPcqD+oUxo)Y;g1$C{UrRxpQ8W~nQ*`Ny_YSf0QXP!}h6rzk<8JbIV6(82*xTrv8NXzhjw3tJ2|?{l_6~lN8spQOUc$<Y)YGgJldc!{EG|tN_6^#WmEz(NNwziH(5*Q)sKDTC4?aDszPm6>Vlp|k<05X0E4K*3I%q3cEwJpbBMpf&xm_n{V_#d`p68G-!RM2N;OQIHr8z&;26oFFa!DV-jQ2T~Vldl!&6thG!Q!CDhL`$?k<QkOjYwG|KgHamBl#z74`3<7GicN+$GG|CiXO%W"
        b"*d@xX3oCncx`y`$P`3yWwS^iFXRa(OnR)#+fOQ)>=$FJyjqRcPAgB%v_Wg!Vf)*}=S=&YMj?+(j*?WFBRe-&`V=%bSA`ifIu1u0Px9~t`9eriD6G@|mN5-xrjrg3MYX#BK|16-W&_K$<@qEdsWPE$=Zxd0Gpo@btQW33+N7Lr4D|s*(M7{@O>*-WAU(4@P`6ft^eeN{3b%I@2d9x00^zw*~RonUF58;w`{q(qDZDvSFHp^4})5yWsS7oq4m)aa<0T~!b;n45cHwecM>hX#!?39^7WzG<!wA3hUe9APknYN#NKh@-<qW&76!$r#Q`#rF}FT_F&HL__mNI4UNu5`$H%YxU4W`d)<odM~7lRtmK_f18#=wH@k;%<MdZK+^88hXfG%=D`Jz-39E7#S9kwYf{}XSZKY5FpHrOOTGrCM%>TDDNPy4y{T4YHHMX3W=To>~$?pM~vG+Q9JU}jdOnEl2OfHs>wqj`{~LD"
        b"O>3aC*DrSkONicm$|;3$$R~gS+TZ3nPe{Ct$WcA{I*(N>SEuf1tY+o%zN4}m>O{nWS^>7^w@)aI`&+OD{#uLP7}@82M^Wz|tz8ZuB;Vn<G(y4X@EdQkzhDZvT5eYcN3U13kwyvQmKWM3m+?)OpRu{nEGyCp6QDFZcT9ypZpfi<S2p`1V)q_ed$5=ORY)*JPZ^d1UkJ}W#+ghFp{cPQE2@de$~=+Y>*2Xp#dA(`U4Z-xUvNKqsj}NDX3-vDlHB_bWG7IsDLFO&oR0hXtn2cOcWYm>$pv{itOhbjDnp9cM&+p6>uCOeGM~w^a`3eSrhT#YRL^5?m^3PA1R_p%f6$?{ehp28$8}?}P`MG&V1dOCoUO4#)x!uQWb9f8W92$1Zkv!5TjQh5%$#FyS*pS!E7@9NeUJo;K#YdxGPLGceSl>U;t?Qkx<wgiZk70{vCGDb`~QMU0chXjI6okx1^r<bC0uz-Z!hXF&A#?@"
        b"oJ66_MTX|@MTJJAj<%xVSgCqS28>gaqa<U&=|d`jL7;_$YT`0}vsaq`wiewxad%xqtYndPl&9NAI$)w(2d(XeC8IVnX_MJ)kbZhS`E3`yW4wyst9kpw!gUx!hW0=KlIvz@WmCpWkmKEIa=aDc#QM3~vu&x_Q-_-<zvBgKC61GHQKDsh4PrUJFq(3_!m-b+g~4ky^%WelaR|~|`uOWS;kaFA?WD%b2pXpx+aTuQ$}PfKbiC|3m!~FpLtkIu=glzQ038Zst^v^gcGIS8-Z9N5m8(izDphrcz1h0anNsOFDRr=!S_>p^hWwJuu1EEq2sO!}U?vQ3;fFoj>S7PE?69`{PU5hGC-^e0;zEOZF+=L7nYOUDe=F>|CKDiW?iUf9(xx$XIkmCcEUB_4oP2}bWh}dE!i8ZiE&v48{Z(JZ&#$cukepZS(-o$g9)w$>ifSQsLF{Zk^F%-VuYuD+>@ceM$QR3AN{&T0RcUW6"
        b"bKQ&{w3U&#fd<<SJMc0@%}kebqhZIn(XcK8$m7h0DBE6&Hij(*A#MzLz@wm{eMi8(d*kQ$O&`9no6$EL5o_k*J<pA@6#S_x5_Q|7Jg1I6WoE*(GD{@O_dyLwyQ;(AjJSY{Lqz*TU{w8x-Zs+`jiw;r8%UPqhY_0s{FsgQn+h37dNVi)<m}V^X_TZ`$WW^%TN|b55*1!LBuJEI|HH|AE&N_|L+vGNcamvF_X}pOG>XPb1quFrhg@R>smu#1U*Yv&zL1)r<dO}L+6MsffKnHj37!NNjmm3zV|_O?|Ag{I1gi)m$th*UdR{>fK89aPm785R583x}Y;!^~eG^Tg7om5Jm8o)%fRM-(`+vL$8^+AkskQ?oR0FdwMLzG;JFs)(p>?ZA3aX^3(^0_I>1`g+^@{s5=1jB~`KrYRd+RUv732JKJj>Mj=f$=NSa)~yO;*!*x+hiMTZ0UMl-kr4NE3KCOzER8yE(EACilhX"
        b"(rNm+;AVB{)iKZX+UI-RaOuE4`k{gx;rySEfd}bBd+Ev-eY8X^f2Vg~7#NvQ))m}bZ?G7zIVa7kT+rP!V#|s@B0=o^N$%Q%h{?rL5H<<8!AbtLBFZ>WRGQeeauf8&HS=tjAp+WEgCMrXj&x1McEZ9Jd>9?bZX&J^ullMH)D;XbR?vcPi7;?<zZdjoi>XQh4PC~#^j4Rs0ZYE#X8QrDMR6T{#=BUzG%S^8w>L#wqM)uKUQnt^neV>>?ew6tCe9cu>WN=^Y=+DOft{fmnDS^dvj3AMBK(wE3>mNzHfhs5G1v)Swd?lS4-uabt+7JKwnYwzxXLlv^_fFh3o1;o&rzv|s5Qpzt^g2HL!@gplutGtNcr;}==L-}cECU|LOuFQ#L6+F4z%-icoO;Y2P+_MQ})9;V^SyP%Y~*Li8>d}-rMlD5zD6Hkf=_0M#a&$&zND-@+?{?jUysvlS)&l*b5kqX>i<?XE4}kE-%9Z"
        b"577{tg`kvWLgRsFC3o4Z`G)aMXf<bjt06PA$iFr{_43wzkPVGv`Yd7Q3)w^WEFk}fo!}*b(aPJk%M+@Y^UFYCx|I=^wdAk)4-E6JP|wx8>SPY=3%A6qh8K6Y3OZ@^Q=do{!#?$0)nEN!!v6%ar5^$1e2~UT@t^o@O#%z<2T0^mga|9h$N|3|fF6TOU)$3Rq+$vgV$3Mu`Av5b^{ba9Vb{a0Dx_u4+9?e&WqFEf)Rpjh`-tMmB!=JBcpK8TcU1<Vfn~2{b#fF}7?ToOSG|nXDxTKkMTGXR2#~eeZEIGs4$5_VH=bc%MbC23vSEIZ>~)Q<o6KYBm1gQkacfrQ<MY9@L?BS-Hpu$x_@}HMJXF%vm6gPkdkyNfcdB3kuH2!uRgo_UN-piT$KI*@Oz1KTHHl(}hL9mvffxqVPQc43wL%oQpG`Hn;Smzv_MDAc)M+_#B~ZW_3Om}pL<3`nN7)|uA;-j`I;WFVGwEK3"
        b"U3$dz|3%*)6LO`BJem|XfxnnB?-SN$(-yp#9Ef(iCqZe|xsTb(D?^l1)YW7zRB-N@jBJh8+|bGVI9eg3G9%hU>7#k#YdDz2ebhdp54`@$4Z`_Sl#sIVC^Gi=aw&CvdYWh!LQzIfIhb}EmLp(1g>UtUI&&DXt#rEl61r1>IOGysX-8#6<Esn;#x2j|<DtUeMis=)p!xZ@LRom|l&Xb*{wL+>tU_bdKKYvAUK+1S@$SSTk#~@~X<G|I^Xs(U_9$l>V@wi!`Gqv78D+m0coKUlX@v~24DYSVO7cT(oQ?}8*CCBa4QnE>fQ#3ZVWy_tux0EU`p{#%$}kOy>Fgz$gHImz>Rg>Gps1lCE{LU)+{JHLJOVzlU9ZEa5~$qxhhfqCOGqCn(pE^$y*I2Mj!I`+263`BoO!+<X>1Mjb92pux$UW;7tt@Qaq@{pb}H&QT4wqu!#gkB^HxZrKO~OMB{W(WUW^qwZ<G*j(MNUT"
        b"F|Y7V^LO#LKoU8NFeKUn2w{~5BZ>QIAz(<a0C1EBC76?kvB}4g4LjlNASLW`%q~k+mA;-ClrEQ35BcP$ISqAaI`?ljb$Z15bVu?6J0na_@F!S@N7jeh6|1atk*UPr=sN!|yOM)TS>=__nGen2F*d0YBlI>8iQcQul;$(-HGy_9FbtTS@f7gYgNzMly#xo&)Xp(@z&$;|;Czg3v6K|(_l5jv{Z9fL=PpaOpU-~I_kuq3ppGkH`$QreXz#1usR5V3xXhU)I1SH;U?oFINt79MnSk72-Y+<y4rBnu1Kfh9ws^w*P*0Vg`1j9hxGA!X6Ir4m&NDv=X6g0pF<^PZNWO{0cX<QrDzO6?GZOWY@M~5Q5TJO_#}`e=5Un>yY8+pDF(b<!puznB$!MEoTIU<3w~+E&fDEaXW&_rVNE+diq0@L0+PP^t2><qRpDSVcy9}vh3go{#E}!U^@*U8~vA!b2NyhT|HDk%$=yNhN"
        b"z=#kPeB_Vz#pmBNfQT(>EiI7N&bd)-eD!8HO4~j`Ohbv+rvjj{VBrJsA<chd?mhWT@`V^$mc0P{eol_X<*HQ3b`Xjwhy2&JXL^Fm|I<yok&F+}FhGfbZ5vGsV6cpCQynR7=Vt$={u@nq@S7p*MFY?>O|6ajM47sMSfnS1^GqcR{q$b^ZKxx|Im+4TQSSaNUMQ-|sv^?|?VhD=)*oItbpGI`DK3l8Q7e?RwFe94Uy+9F1wUaYGFu|AeimNXyUQI7X)>4vnnXJd4i?seWJCMf!@b51psu+j@fTK_42Or?*E0ENqRulaa9ZA8dj~q|XJEFqOdCrG;*@KMyAZvfTSwFQUUo%`Ss|j6h85W-COBj2{P2D$ZT~<`<pAnFl=ft8$KFOB7Zl*0<`Q;Z)6c$))c%0Y-k3->aq2PbY&9?E<fAqdOVwq%y|EuN9IWIi&%Z9F$4I=7?-A!B#)Din8TS5)j$A&tb~xZKteF%J"
        b"7Ih(tK%zb|`H86tttIY@X)eBc{gc4@ddH}Js;StwqDjIM8TDVJky2q*?O?aseVwCD*r4OmIz`w-D{%m#yZYd{w?UZoaFXO?kZtX<B=B1Kx#8i?9#AYdEFVrk8^EA%|Cvo-F`PMD)flQHcE6gwIytWQpx1_-mr06qP#t@Wjyql=u)d*#Jq^HPUUooPY$3k_Ja}OHm4hF2QI(TK)GmRLLimEHo<k(?3cvF{g1XCBbAJR>Kiisk`Q%V@bP*UM;;sovuSV8E?waXZDB@zBQ?4yKQ<l`K&I%LJ@R#e@*3|7h)@26jUolj!62-JAS@565)noia!?fK-;aROqJwxROgCGE(N6dNu@k(E+h4jx-;}tPyovI94GJ54$>p3yG*8WZ8pihJ~68UH=&I-~6a!3^GE|AX_w@lkzmACK45gj=Poq)=;@OfQz>pG7v4H91;N80m6%@Pe=FWK>tbp?4T`oXeGv}oN`{yE^@?(xVf"
        b"Yyseirt{OVsq@TU+vr<iWQDWqBeO(2*cD>;`l?VPdEma{%2_z`Te$f~`Of$@zbvuboo0<dv`p{_1=Zfx+S(3#;6DAxTI$wzG_ys%gza$-Q<CpHV#h-{p@SJf72$oJz0qYQ0$!q<LPhKy(?F}sqk}P#0I8CbK|ofZWYJOl>GHsL8i7~pAwH;hKO33ex-HjIs}W|>a=73m-YgFI2B`kh?Jm>25~(3{`%Hmx)qe9^Wf?_|)yJ#K8)1eNST;*{q5QfJi%kAZO=T8_{C-_v$wfoL1}RANhK%YHG9*vs-9L0Ch9n9EWiAEz^+Mc&%(K_NHRf%P%(vncvR8nuK<3v7HoE!rq_sI3Cb@^*)z~+omalEvkLXz_KbSZgGQ)kaFm@%>t*TW@VVT%%LJo9?Kf42teK_4w$3Z9up4@=#57JE18!rn5!#XJMP^>)koS%^cz)!f$avlX_6O!TNb9OSxU9b^YVIDKLO}<V0k9L|1"
        b"F;cl29e-;aiEg|l=en5-${^MubB(oOk$IqGMI~8;_4+mDJuuJ;LVmoAuiV|Yr<?s_b<LXLA|X0}cO_R4L4;j%Eh+tMWm28ZVXZUdxQH1{A%aPLoc2nbz$E&=@jiVF5M-?fmZOe`e!^w5lQ3lp2)f4EyE&V1dS9mzay$N5#q2_=Qk`=K?Si?qwbPd-$TfWH0&7oDoIO+YMRiw-HGIEU=|-`%_3eX%xK_z4GH;u44`wG>wNz0Vhmhvi4ZBHpU~OC%$H)NpTqAy-Xa1top6LVVuM%~OcZA0qatpE8{>1uYVJAQaDtKBqk$^p{?NKv@#_T*{sZCm7oX5545b4ok-ILF>OuUNY9NPTfVf4asn(MWK^>yK~0>O@RM7#j0WmIIF?8O(RXBLO8Q5A%LOKwVAG8m$zObfMftv-8ZNmCCJgm%0ZSV1VN->jo?z-aa`BHH7NBNQ-FY!uy5NCh`0^am)3^LMUtj!{OePSvWI"
        b"_Js>Y05P|vfT}5jvtz3wXkUTo;KMl-z%_H^g#gO9<mXFe{MlC@5nMO`cwcrBIzyAPt?PL*nS4rh0%K}s&39Vmo@WuIqs={0JV4vB61GKDy~3UI4&LTF^o5<BJ{{sIoZvIdytMk5k_E+xilRs}T6JzL&HA)qTao5=hnx`1#;iL32Nj7Y?v4;p$71E5Twy|bS_$&TJW*y0A8Htm0T>03sG8OBu=Z(_WLl#}Og#p%!9!lWR+chHERXEewgLsdBmttiRr^j7i+G%d7BSQ!+f40lfY(WjpJ0v@NqHD)A3oV&ND9kOWR5o!*a~rc2+V_G|LOM>STdm(<e@18B)>`xSUBc97~9DqK~tGt8z|kAn1tY3b71=@W+i9^<%MqjC*%Pj$bAkX_i<fm)IfPmf=r!33DdkSMoiC9f&=Sqf)H$S-WF)7|7Yh`B$EU$<l!zegL6UM$|eUw3m%KU<``4C#LXUi{qx`p`Kr}%_znK-"
        b"N0}Y`?#m{RRCnW}X99e|XfV^?77wTVcTZ0gy??k4x8i%ukD*WdZSQ=^XHL;a9^{RUKyq<?!+hZG)DS+LI^#D*s;d7GAyf4WwP!!d3K^ZCK)g2Oa^UVMq$ybpgbBo+by*=-*lV!rp_e7f8}wQGLa0<B_j!%tzOZVRs?j36GyF~8P{*#J40lco-O5sYND!O<L-hVAn?8WTeKvNqb5jlfuZ{L0mtB{v5d-v}6XG{UZq}7O0dRo`6&3_pfSmWuQm;7GyA3Fu<kucPRucAWV_yv<L@1VOQ^YkezyJUM{fn6QP3R<(00H7Im7W3s-x&?5vBYQl0ssI200dcD"
    ),
    'X': (
        b"{Wp48S^xk9=GL@E0stWa761SMbT8$j;Exm`_gw%2z8)+;4ZtK%=RUQ-kqTo|#0IXz56ip%q;Ag?)&Y^lfwv-FEiMC%QEX0_|7w}Ww;d&%{?ry!u=~0WdOmQ*QB%iFitQ}2d=<Ge|Az7Fbyjd_RI#1wFGsIeh<B}_rd&z9R8&ESenI_=pd61udjWMqmuS&1gbo-VQQDeujGxW!-yjzVixyFn4ACkny@F+SjXyjzmp`2$(!#a9%25(=F2}LT&hVd)$~HgpnVV5q`JRSti^E>Sp!<4`lr5$Cw4$A6S!K#<5ooSe=^35a*1xIM?r1X~Sgcp%t=reCA}BkZhk*u7wPxrZSDZ-UP}<}YY7Z<=9T%mhERq<))?SybwifNALPpz;V!(IhF+LXg<FM_8*k=JfLpduyh%V<;TZ`uF8FvyFE`#_wWRN(8#fL~)meNk^*!mpt-x&Ne401dex~fqQB)QwiS+Lbt`Je`7W8L1*"
        b"D;i<0qd`<KDPfv5fju->&jnz1eDKmr?^mpiL*NOSEnS}2AWIhXekUbhWotyFn7>N@-P7*`isyYgYB2ja(3P5ezeTmq29%*UZcgI%6;AYdtb3uJzI&Fh@SUTD-7FsXve$*xt@cI-3qb69jo_;O^_oRc9(B`Jk88nW{DqksN#RCymgx%n2I-dZ_31O8IMR{x*-7)o&z?yOH}N-XV~F1c+S}n<&%mml2$rh<ah1j6tJf2g5GpO59u+i<dAg4s<Z<=0I4wW_?UI3zdmQT>b{<R@&+P%o#CnG&ZE@P{2k<d#1sI}_s@JsbwoKCxq=iYFA8IWnL~g050sRVblbe^+>mOQD^MsSK#Pp>E{k@`aN7NK*kDI*@B^>-pNeyhN3Opb4AOHEHF}MeaI+F2#PtU1-#BjPK%WM$~Ig{yk<)gwTtn(`vGg6ndPDPdM;p!K~aH1uy1GrLW#|@X1J$_3+iSK+{aw{WCp2;YG=)GRn"
        b"J7T*+(FyHY1ds<YWFsyvM5eYS!5M+eXMkB2KVh*!9MWp*i@wv19QX{bW*7Y61T2_L6;gw>J7;dlA=7llfr^UVNan&pDDO%L!HX>g!AXJXP5%5}j|Z0!2DD$#Qc21lE~u9>*dc4xy(3{TqVerS286p+wJzg@ly4~)NK%1<8P*4^h`Y@;EN|stZi<$^B>|0*=7GqOBeIFVZF=5x$D>Oo@sZCH{Niuad%Z{z_|ft!NwI&4l2&0-daB?j%rAJgg6VSk&b(+sJPRXLBZMj$sD>swIbt4*SUkih^R(ktoAWqi&^u%~RG1M;hxEFgroh;oX*kA}`!WnY@nAUeVT>eNMXxMPwX+TZg&jyd6t2Y?w{bos=5{E2-l|VI2JEmIxm=U#`)@t5t0OqSv%XHGb`#+1iMZgv)jw(Q%U;(m5Tk~U4fa2uV5?D0d2jRjV?*F+E%+}(#F-G{bj|DSDjZqQOsfVHd305ms7B2uf;RPD"
        b"UfL0z2y4`Ay#*V6ey{p;x*t4lYZA8q|0r>PbPtDO*lYVH(j1H-v;V>%8Y5GOW<V7@4nieq7gWE?^$NiWulh46_g^Opft8;4Nkd6u2n3klbnh2H?8_?5KIbffHS=f=L(ICpla+#a4U%be{{{_=C7R6$C*gjZy@7-R*}{-9veJnNS{|s2flOgIgYB2<h!U?uJ}+R`3ZAJ&LBs}dQ}w+)hLh9i#WFc8yPBKRJ>GHq@n-z#&~)+6x20+=q+FIUn696JvdZWcajrR6ZlpMwNy(%KGc2TurAdM5s2UzW@|*V|zG5X2d{L?Jf2}9zvk03%*GFGSm6UOnZN-?oTw38rAyh8-M_+Z8z>&X^6-|^yuYdp57yVBw1CSQ$MB~xA@}c~WMm@fci+;=_{+C_-(y`9ESsZe0LM2Wb2HJE5n0B3|^g}!Acs~qSztoT%&RAY7`8rnLeV8jYI&{M^7Mxw&OA!R-yaao1Ua{L6ux@+`"
        b"2VoBSfzOm(4arj;s!;$S*JQgdfeoLHbDOQz@P2-a1vOfJUND9d36nadB37AE<vG`^I6hxrtyW*IC`^Moy&)q^7Gk$+4X)tjTBpq4CSu<{)BNRf4)Du!<)lyCSZL?jCoV8?FJ1++G%ld|8^F5I?=|N^<lo9HOh{BHp85v2Y8MRbCI@g_66e<mC>xF}aLh=vEKBm(;R^H@29;$y5*)wmc>55M&~??9T9CW82}8mtv)@$g#aW~^mhM;I+BVKpHx>jHU0}wXVjZb?Ku#UHO!E)kf5R7@y0I$DASnIgh6~1z^)xekAwE9up=utmltnCle@Y|yaEqKw&ib9(&kVGE2=ugBD(R*5o3!9~F}|M5IX0T1xGtTmhXIcn6I=HKz!cSieDv(Fi)jVJu*@}|%`+X$_>k=`j@I|SF$QxMV;EQ#p)ob%cvYr}AthKqaSH5^wXfb@0b4^K&L=M~Yt16Jp){{OHo6_Iw-Lv(bnySF"
        b"n$n-_`12XEg2YTgzE7jk;w*tqDc);x*X{q?#N?fj#$vh;4$6Z4eA7)N)(DB5C`RS(Ft*`}*bkBj;G+f4b5poP+S5H^alcHWCL$c`J0!)vD_{+Jj4{dV=eqNbY^#^6whGBDZi1|!kyEGtYJhyeNgB24;U)Oshul2f$cpVamu<BcI@6TjaaDH2wgEA(E@VF?<zP3`Y3w;8*M|w|z+w=bA%QdGYl1evC2>Vxv4hJx2mCnysg-_>)=f!qBDkj}CcU`IIT$@tdc@J{qPu#M2&2@3c0)sv`VU!Ob3`E@(-7O`_ut|Hu}3VK!n5jC0ouUr7m^q<jhs5wmt$)e&(DE6pBgE54krvuj0}Fj9FlbE_k2F$>kC8pKu&34jP*~AEpA#IgC3ak)Cp};een$Nv2OjMkL3&w2Dl@<7&2Y`5sUrOHbhJGtjTbTN?u{V><lg%@h~nQgiD=b<Vu%>Q+nBg&K1rlo(S1K-nMeUwf64k"
        b"R$i<uiPHdo_1I1-ThUYsSk#IC0n|~<UspKi{BoqJ=a-m(z`~5%7Ko=&z`H4J*3m<%Ju$rfL+->>-Jp;Il$gz1v31V8J6LRy1EjG^)(NG`PZ_!t1J!HYb|6C(bno<RY)oIbegH@=mZMCpbe|go$koX3Hb(+gY^pNRz*2Wr*hX^5*XP7(L>=|Yqgg1^v5#)%gVYv>SQB20&uy;2ilk~BMTw*fLoY{2bd?*s&K{k|iJn?_^k?Kc$Sf;IXfA(Z)9b#YWb=5fr?BEmN-(I503vE_(kdb`)<9S<H`VWN;mRLmbTwr2OarTFGAj?9D%xd^ew996S%^0_K)Q{0)WbgW^7&vjTtSv|KeCZrw?DeLJcR2Y5dv8fp?rudk!U6VHDGwhSR}VRua`Y9c{O+o^ojB2e<-Ss2)CY?T-sV6#X~Jy0?r+kr#LRS8aHZ=kt5~J*(_uQWa5`B{WIkJ_nme_JA2Qc<3GZ&bp)!|2&)p0"
        b"5q8fjDiWVkV1ewbB4?~oD51GP-Eaz;XSxYb#CQO+&@ob0HJG=v=gq~Jp9H07&As9?fw~Vy$21t?Z<W(Qw}xtemfecyLAV*>*w*T4q<Xdas7p^`Fix%=Y43ja$0~yFfPKbd2j*f0=&%dL2oYy^R73oJ*PIN?7YjM9*|@A9pa?JLEz-zSwm(<zLUIc245VDWCDl^&`O-mwT*_uXt0%tPM<1zXwRzl@&Cr&%(4`d2g>Sde!Bodv>36#XY*42hWAabqSVa3Mmk@N2$HZr1tG;Rtb|V{H{I8ONh0wt+Y}wFi=r;3&--hiSvxnJAO{wJCq8Ws8ZNcEu;K>RAIdERagcr4D@^YKvwYRlY3iM2FCd1*rlrZHZ+oL#@Je<WX0F=JwM)EpQEso&Ov*-zpo<ehCwe_AWU=}aS8Pm7Ff{_?eAIvag0FonQ)T#Mx$x8R<>Lg_IYN<a!6R-)S;3iROQsh1*M|x+6<#)D|5#%^6"
        b"x01Y!da53COWePnNW+Yd#y9xDWk@8|iLu`g^%jzu3-0GGV}I&<$t7qI09WP-t<0>A^l2rY=ypqz6bT9ghhw5A(mP;Dy<y${8LIP~+<-+!2wT1ADT4GG<DL&B`o&WT*BXu`%Gwef6CuzAT~I+Lt-QW@*oRT&(I=%AM>?!)A<kQTwt<%d3Cu=Qf|M<z&W9j0W&X9}NlmjoV$?bhpiI#pd#S3Q>_%JX3}-J($Ee8MSgI>htSUyRy0`wWmC>CxkCtTv6%2|NRhBkPW#^<DS_>Y}Y)C~bN7HRcw-H|*iq>W3Wq2+WIb_ul!J|C!d&NO(ihK#ol<g~-@@`_sa}w@*uM%XFzQKT0THLmHjq3W~w)fvCoGOJf1s?B_Z?5)idZWh4SvqMddxRF^fPk1SOzt0O0i}RTZ_%LwCYC#L!%DUdU2xz!>lHY*d0R4{s3(r_PiUV8(;v{H_<Sn&P*x(9qI2>xDDo#*i}cuKr{3Jt"
        b"R$wjbk)HFIL}Z>q^*0l2KyHvg*O*bp%!w;wG$1jgx>1{B#egvwDpEr_VNCOXpAEd}2Lr5O@bRpMDg9fvFc1r*DW$+TAgB>*Tx`lg8dq$ym+3OfB+EMa527g}*R0qK56YCTKQO#oqdoz?aCpa^0|;Cd;I)B_LV7lgkr{#SkYcp+vo1HhSn5k=3ygJYH+u$BCT|^4AcQg2Jvd;g<C`bsiLG%2ND&hCU@bj9vF4Nf|L8QAx%KziNpm!{VZ+GGN9~2?YdPWoB>_F=EVXO!yI$?A-gSx&L||{;i!Um#UV_IZOPs3Ag5!De&Wcp-<=-k5Ot)q&+|>~2a&;}ebC#xg<~g<M^HNJW+i{*emHIQ*v?Yl<!Ii*qK})y6QH7^45pxVH#xeOLth0L7l`$m)Le8egDGw%RkkLEAOCV7prHs|cXhBcyOVWx)1b(^VhT)L#O}Y@>f<6N#sdWGXwbfoL4Grc2orGs@vO13k6Wi#N"
        b"Ap?qDlJ+MhI9FmG>vs%+X?Zd$lEsHPokT4#%=y3!jjo4*8WFgV&f)rk^SyPWw$5P%if<31ldsTzKrbS(x^%{~i(*C%ZeR9GrBIGNlwH|jzgL{OEqdF&P{Z4v1jUOi5eVOym9|Y(B8A=^6vk>u_2V|vJSoJIrOd4$02f+LL)eRK%tG8Gn{85!+VA!c8V-<xL8CZMRqhUCk|&%Ff6RZBr=01d?!u=b3TgwWcYI2sN2s&%?x58LyVH&@IM!DHw^qQ4Z3S?jlU1JJsA6kMt!1R<LMe$7d%&Dr^Re|4(b)ox+MjJG?TlK}?D`=h{IbUn#~l2f#uZf&$d%cN-UN_S6w!^o$YQHJl5X$+q(6BTm8mQZssEz~C7rq)h797n)Z@H5lM)MVk|8tHIV;B{^Y=Pd)I`Q~#Em$FzS@44wlupuze-Y*K4}1konbGNRU4!7NSTW^cEyrp{0_>T1>JKlCpb<%HN2_AFc2!B<O_FS"
        b"4%Pqam^Mc(ehplE&6A1fLD!&!qSgG7P%ahbq$eZ>GgaJswL-0zxg`|crMp5n*)I7(E4^f+uPyxNe8#$7^}~-jVaO7+mt;QDDYXGi?RD)d=TFQ^a~%Yi1BSW+c^8tNcO$1J?^WO}B?s~yBGR-X)T9Y$hLpo>igu+$mr)!|i4mi|Fnt00!z*j!S(N?JYI_QSw580DTfKe?!!;?oDjrOENS}b#z0DFv)AiJZPNU7Nu&|gN<)b?Vk<KG;KR>Y^v%}2b$z9iGXr-HxUIT49%>IdK5W{h(87%_ElCa=w2irCnL#;s5^Ut$~wyaFtj?%NP|D0>c<&NzCzXw@Kn)##+vhJ{BmC6)fCVE+V85fvc3*lD>KPr2NLsg4S2RtxaI|AA#Eb2d-v<W7bg2VxfMJLLdEY;bnf`NrWsIDtZ`8FQuy15Fw+g6LfmFK|wybEprWOvJLD+J*t%cD|P+5lPLSLzpX;jIw<7rIgSB8I?l"
        b"yt|Dy&B|VBI!#50SXdi6GI>a40+S1s;;}Fk-(4Wm$N7nph+X!YJeI45St2TnXr^#)Uw}@X@ZnFO<VnF*je3xibJIFaskys578%+$X8Wkaf_&lcAP|yC!y5;hEjZj7O{UV&#3*|!>gct+CIcAo7kN?763KXhZ?wg)gO;5k`?aL`Us=JSrL-!Ub(WYi`*h=BK9jRIXTG`I4pSf$={z}7;@&mtlWViY*vhTT<7T?RO@-a%+x{Nt8-!y{5-jz<oAJufO@TxkNsd1%h7P}x-94CUARFCWai>1ai^JQOLWG7<qLGqV`&%U}eX$mCJY4GX@mY?+jG;D(veX*^zKA?55-gwcymlX-YEW`)yzG)|-z~X$a{VUci+&ExIfaL&{<rG4=2AXafKBD=mi8l85N}Rvvg&Tb<2XIv-UcNUZHk5@fb?GToaMlkL(UVgN{m>*@E0pzL@|`8F|}+qKXBPgrpS?#xG}RT-qwzk!>_61"
        b"YrB~3Yg`f%aKbvdaSs-AgC!kv=z7l~0-aK8uV?gKUOI^7Etex(7=!Bv!<ww$)0fkUT#_s`7eOHfJK)5;1E=EUIBvENQ~?!KLwlX!CGc^so?TvH%)KZIp`DpX)X&|=?Ap3bsJN)cq}$uhY(YCgetmoDnGT$H@H=s8$x0&XIrX;DKY`N({h`dQ6C$ITk?b>!Gy4(RTgKpfk*TfQ$d*`cyFCUdPn+eoRpLhZ273L41ryQx{;C*x52Pq6&%Jv&RaUH$VPLmpC1ahGjLSJ~dGYBKQwH5j2Z0yB>wFRTHPKRNZa<(Cl1ccQGFpvq1z$W)P5@V6Iy>ZDeWfAGLO*K?3%b)uJf7KWkc|-FtRjFTsH+Q1Swf+in0z`;h}&XOL?JVi{lBdM?DU%($M+y&mqV~957qbOcu)*^FZMaEkkE@&D0u&$69rudu2q}T00dQ6_R=vtAJ@MriA+X~Ih-CFDTF5CUfoLku&k-2;adw3"
        b"pc%9+?1k7dX`mokWuWAo<+i;T`=M&Ew||B76+|QJX;ggnE%5z0Bw@8iTHqO@Auo!|@rz!V%p<h~j9C)e3AYtlrmxf$tVF6k2~$9<!!%JAdKlyr`&IOt{YMEB`4nXpwGLL~EpHDnsSz;Dy?zVdw6fu*+Nc?>c1-?sYmUn^{orY;X&_OQ0arVh<{0h#C4VV$mJ1{~CqC^#`s;0QwJq}jb+lXo#R?=j(`yQ!H){K~;ibWf9|Ye8w|AX)(PD3{<=+}+N@jqdN|cr%B2@N7b7!?r{M5L4NuJX`H|!ZIph(0!zFVfM_ck5MQ6l0?k<{o&Y^nqWk8i|1kp;~zM`+Xgh^o%F*#2T7sfp~?H+%xZu&6fBX*((Tl>|+l+pFQu*?X-WUj$Pl1NZAjSNM5@uhzh}LJEeKTw_#_2gLEoK(?XxyQOcas&4loQT&)FLXdSfGRB!M*|Gitgb+ODTS#NPt)t$1>nt6DW2wh1xiFN9"
        b"neq?tzD3kuZBhYKn#)l+cj7TRN##&?{ZqmaJs)$llLzThcNXIP<EG``k5D-Qqb*mGcp=kE@(ZU?7~di1DiK0q6hV}jz-^GSwQ<*Uow!$fpG^+*!xXu_zK~#M!M==p9sC`{uT$>35LT=FI4x!#0hGqla_avT859H6OG)<zL2SEzDcovaG<GUyLr*JExeNTjOq}=s+W(YOrbD<hkUv7*+Z!rwSGSZ@EBy=9<265cGqYPdjCbg-hZY`sQ*?u%RJN20n%q;&yr+%vbUZ9=LjoQc@S6+UXA=7`3f%Aa?PFKo)rSkjex;dGq`o7Ey9G7B5J-cOT9W&%!tQ32_qu{d4R7y|Pv7vMe|T~l_+A7U48-$7_=>vLr^+trEOENDoe{U3p-|x`s)YNp$mx{#u|H_f5K&vL@0H*Rq~NY<KXwE}EK#Y%7%6dk#|RcVLKJ~jQl7{J&;2)d26eEaMYVSjN@sUyTGz0tH@RY=1P6s3"
        b"h$4=}#koe#n7+5G7_kK9y{^|q+VD~Eq!DFQ^;ZL;Vl(K}Y8EcGc30e<dDIDQ?}z|JRDkIE-_^k!u(T}sneb3;p^YX{P=&m2BEdqZqH4U_@N1v<XIGHa2+jbHV2&m}<+%}%1=-~V;!h(-HnsuPC;3_tWt%4z0al)843m2<rXO*slHRjnnjGMg5L~0DnWW+l;%G?(BT5h9E%cm%<}ae5Rz=*U*xj&1$TjaZXH*~7MXot{XMUchQ};5Hmmq+P>B<Kycz`^nK_&Xi@CLtg9->*z1nDwUamv{+|B0QI^aP{GyxQ7_y`Us;^}Bj9)W}psDR&Qt#)o*yvBw_?;Emk2=$LU8f*~LZD;soq-Z#B~LbnD(6<cxJqME0Y%<KQ8H<JH>H2eo6W`Z4iE)InZ^BVcEEE*WwZpMrU6|h*4+}lTVnylFpMY6OOVfcew*@M|i!DVsvnL|r6xp)&cfz&tXNM=NkjzXn->`f#?8{QX7"
        b"Zx|>-xX<oKmNnf?Ddq}ZYY@8l2|cd*-rETYn>}r_YIE|(9inBLmayNwlrWD)V#&*VgRis9i<0xhKXGfbb6gp&+e3)oL(zzX=n9+y57W@GNlAvk4sbMqaI()f44CoMiQJD5Q*LWn*2Td3r=Pr=yMl|ZdMHD6Z3PS|iy&LvMs;CCk4#(*ZfYsbh8iXQBm}xG-$xsJ7Q({T9ahgt!+K9ZtIeoaZ)J$P7SKg1l_6z#?8BPga!~owwI3}<8Cz()Ufo0Feo&kbm#!m9;2IRxoMg)a=LMR6Z3SVFq489dPP=tF80e)2%2bck`v0dhH``NU#Vt6ZNOfF`7s@z&h%fySR<Tiz1(bo}r0=_5tsHU`_vd#(t;ck75Jqu+!Pj4JZK^Go57oHAQ^Bl6+XlkgKB?*=!YrN%@bqYtKaM$(ODn>N)TK;@fbHr64iIGAzU}YCV`+xO(dtcJ0lYe!QI{jO_!eEk44-Cbk8mlz{gyB`"
        b"&2U{+@ozDD)%bL0T0L~>bqW5AWrK*&z2_w_zb`N}Af^Li^y-;8RY!0SASreJHtVu+B4bnG0^s))673MhBo8~~4>~{Y#UdU8%3;zOee{;0kz0U0Rls5@O<bx>v9~Cy#v*KXwETcCmK`k24Vg`)Hvxu_e1Z4=$&FWgRE3Kay~D)DpoNCJJ=vREYINcq8^0r!hyzQx&2kom&pYa76ktb<cBw*<w-H89{%96B$n=INF#7yfq-E*gBHMVYVNY%z)S;&9c*Z|0ge8H%Q&{hCizBJe!)u>I5Bhmd7R<BTsG@nOcpVBE|FgBVnAgPK>ARxCDAR3zq+T18n_v;bb=W}Vl&PvWV;J5|H2S@DUn!xT9GjW1HyYR|Qg<LxIUv6Ua(WYPjNsPUkM6;_Xw;hvpnkhwNHb>FZ(9DqBGlz4mZX@`ex@qp^&~s3sQ{m2->^q{y8dA-NpWk(slEK~4TPH~N|sI{kee_LKCEL35T&k0"
        b"x=NHu-YDq?mls)q8&smL6x)$GC-P9JUxQewctL}TQl~lmkX44guH7bf(j%eE&XY$jlzj#=lY?U<ddoUr=4G@Z#CZZbR!Mbbtv*5<ImF=eW_3%Q10{Xm%JSa_GznPTc$^G19ArlfFhuD|W%-B9Dgb{fbp|COPDRp*PGq9tc|NAb;QvU~@ul`T)pP5cl=qb2;%@ilWU@SAI*P-EUG9fBUMLSm6OISJNq5rdedx#Mqgeb^l;*k&b_&eu&UjA?1Rmzo_1TJ!DlB(d6#;`@NW9L%axjC1Rf(n(QJ?=dUk_Hp;X$H)+jdLC#1U&(zCz;mq5bpDX@bh&F9*U>W)9TT{)-(yruvJTT2joJ<POI65vyi`UyDm>iUr@^V;0H~e(<a%(GPA`WV>s1Ve`KH1Oes8Mz&8@=V3+&07;}?FvGIfnF=#7O~W$>SU<!pu*Zk4?nKu~%OGD}=LgEwqCAzCkHD;VIPo*^eWC0uQ!ZXi"
        b"TrcqZ2=rqTOGcAGYE->kbVcEvZgW`!8TQNO#_Iu+XY6w$g^I(1x6_x~3I@G(yPY|Y#-&5y2KS~R-!*pn^$ok=ff*4Gn4Ne}dZK`-Oy7RWu4g_J!T*M8_rht)xH)g<|B@p(-n3MU6KBxKEjt!;GTa}M_klq9eJLQR08zwRF}{U*RUSilkta2K2ZS1!ST+1@-XcHpai-9E?}UH~4PdCRX2MNt?Ds9Sp0!)2cGkM^T@)RR8kLqNqo6Wak*>Gei;Z|%i!4D`vAW=a($;}@_z5j+0h(a$y*Dd;40QCmiRCN#`vr>Tf>p=fwUGV$A{jv&s#6Lcv~p}t#Daq^(8Au^>Q<j?7^78P5U!p~!|7(~VYq6^pyh18F&u0G1rWaPtfh5w>o;F|u(deP$j}5)L_OEh_OQ1iLGPUlHGD!N&Y<Fi<Lb_|VJv@Fx!{%FnWsFYpv@idkX`FUGYvh+u^d4#Ol90*&JGiRv$~#C2BFAp"
        b"0zNryI$_kjh3ilV?f7fW&VTa4kNu5O-nJ5ki9-k9Ty1T5zjLNs58!(aL=(M79ey1rdG1cI-keW$Zl&}l;X_Kf+=gSHAibhJ!DnlM!Gw?L5@M|=V>9)oe4R(lr%r8VdLu}cTQ&yahQcBuJPbw^PxcE11Wp#Wnbet+QMduhV)_osUg<=vOuj+kFwoFz6-cji?J+dd=H>wM4p7%T@uHKxY<ricZFF!%ps`Z*(F~SS`CZF_(2}BQq&w?=0p}M90(K@Ur<Lf>(8r@r?sN9!s89mtv&g-49I2IhL)2vAHMU`8(#i8Nsma?p&pP64Mbn3ZvZU4Ff17fHx;o_qFH>>kG{eb=p#3*3cfcCK>P}#B@BeZFAkLvme;RCmQ?~EAqKMC#I&il}h1sTCf<Ebj3>Ne#Kl|Anj*Z$@NPV88SxJb00;#snV;o^|!L|qOhv+qqMx#A<lr<tb*@NwB#tp+L82;&yiH{PK-2^>vpV89y"
        b"pT=gRy6)yyh$u0Yr^{eICNDD!QMWS9V8jePy~nv8VrRCL5N!|_pJ~SceVK3J{<vUNcX$&sF<6$*8Gi~ExoV|>!w2|KK`?HK{z1UttDNc{nQLPX1g3ou)QTkUA4&)H6zP+os?HYW5{nyxED&RM!93Y^+|gk6KJ(y<{|duS_^4`*p|H}fhx*C~n?d>woPIjla%H)FOX^cyS|aw&==L7zR)k(mU@2>_*QBmGI%{o+*kUElHIEG9akU%4A2j<d6FK8L`fSu^JRwOsi7$5jBT?=$LVL=aUgr{<d(}BOj1zL0;1c<`WY&Q^i-Q<hT4jr!8^U8cs;B*^7y7hSV#Vr_z%VJ}zEbQE;#L3v<f@B^`#rm200EOkm7W3sSE%v2vBYQl0ssI200dcD"
    ),
    'S': (
        b"{Wp48S^xk9=GL@E0stWa761SMbT8$j;F`1|(_H`qJ1}Jh%caGx>>DlE@4<5XMMV&S?C76HuaY?|X6Eh{y)WCde@@>d#A?_R#Ig4RWW9!7hq@L(2r%~GVX^xmyev2g-t}Pg>ZJ9Dl2%X^3cdAmYW0T)k0{_^{H;_3z&vg)+WTtyl#*mTew53_N!1y%_!Ip&2e&18h`#UG+J`9i63!_z_r>X7Wnp)46afudm)cS&S<0Bj!ge8i&TvE{%p(TPL65lho)&&ta@Zn%D|79d|BtTax(fcFe9T$Ny~md}MIaq~H1l9{C|hKIk-B-8jSRwHc|mGPSeTabVg~KJ35BuK9f(cn{ditJ#L;w>Gll%YP7HEx>L==4_aoN7L$C-IvONF4JC9urWn`#rk%fG~iM(T8qJau#9|YK_YxnQhtMi%Ovk*!c34$8)GnGAu)5-_J3Yx#!Q(t{9?5PNPX4tCCpu^%Q9}vZ}xs3Z*XrzRV"
        b"bRqBvr+H=mP(ruM;|PxiR59mnf`ofnvB}}0-d5Xm^Xq0a&X%nB42O!*<cztY5*FT>`~e?L`bh`BeD=x)C@LIPtbq(PeADKIN>J#u8~rCc9#lSwOP=Ff1VyZLDjWh7l_=5AA*=R)f!!-^g>f#U*M=>AwF$4f6L>F7MV&!Pca1;;y|F^(Xma^hJ`(<mz+j@+!SQ}9ZZBlTG^TnfvDH*Ci#SVkRrq3*vTR}|I6Kky>wampM%h*|{j9e;M!@aa0H-m95Uk{D;#Z?@ls?Z$uz$Ts**R_2&)Apn<A8-uQohf@l-&j0NbgEwTaHtnlr-fTp(LT!+IbLFhd*+>_O$&4n3Ayawt(R86_1ReE}uOj#;?x9UfAwgN9VawjMxwAVE@v4{D{?=IYp$Zdd+<?_djaahc#2gpbdIbH7EeTRI^&Ax>}aV_8ZEpWKF0$9W%+U5B^PxN!D0&m$dmOkMb=W9|&ZA;SmB@HOTb{`R+{;"
        b"k+)EO2<6%wbP02i6{EL_lCJU#9eWTNbI{DD;()zPz^5#ML!#v>2Cl{dl-3X!LOq-+PrPoSG@>l3aI{~BKw}x3CAm%&t2W_SME+JfSC)*|pVh%J2o;oZm3=-dk`)Ffvtjqs#BTPt^Hn~&I}VUH<g8kL)Ieg_QtkS@;#Huh)ow86Rr!_8ks}zT_uh$5g+-zV<RRe7k#f2u)f3GNx$z(nbL&ir!S`hlvcCOWU$tt(^47QqXn_n}gUO}wer{GHZ<a^P_^MR>W0tGz@;1uF`<wcmZ_x<c^`8jtPeLQNcl%Fyyh`11Yj}s;tn}velBr2pA6i1C!89FdJyoV3gzzwLH=x(TSFb1Y1-GId{jknAwjdGZ8ntAk8eZw&=cdumx36tpBF20yPPWSTo0I07p8!%V%fOhKzC-Av0vI^N8yN!kr%-4Q-ddhl4n~)VE}yRWRJ!_HsoYA~4D$svYaB!??#RH!+hF<`EZ7S|-p_WS"
        b"+siR9^C3q3_D__>ZeF!pffb4yF<WW*0>ppOei<a0A<N4lNDPKnDNf}v5|MQHN#}*&>W;PO{Q2(h;w++^lpV*;`X|ZQ%!w}UPSyaV(KR4ZO)A>J%oUP}XN0_TkIW}&hDfZ7%!nn!175=$@-MO{utLn<Y_zv6=o5aldH@9HPFp(b8WZrMp_i-7ATg&-$1jkBq#*UR@om!tL&&q_6SpV$Zj^?x|Ms%u*P%E}I_jFoG(!~dP84!y*p!oX=zmI($SFVENfPS<9X@*Gvgg7xgT?hE{Qm#KD_P9a#a{=*GU*?`mC8OEwZ6*ZZ*rbVM8#t5E+x9<KmiL4Jc#^GgDQ;h2!B&-)}9qHr2J5+uq^*z0IG6nRkJYAw`<I^y33Ick?w2OIjik7pTFV5OQa|xdD-rAsl+q0!&ZEq*RI;mLflBXfb%<RZ9Uh%8(pR^U>dZ>KV9^h*uc5|0!o!$Dd~g`)@7Rnz5OXgIVeP<urI}!"
        b"HifTQ3u<SqQrl&nOJ5DyGMQZ)MuRHRDkfc&7O>$nbUPy%wcw5scmWVjTamn=O&_vSlaY^xPs4BA8(^iAjF!5BpAl=KEH7paurhdWIZHPwfETE8=?N0Z&;WMKri$ac;-Tr`A*U0@*jgF}27D_Q@ADxwmE`B8mg9*A^PkQampo9_r`KJjE|1_}l$$oJWjau;8Q#^}QyYTd7A&p(jjQ%~MYj1|B2&^Ige^h)zYJ=EtR8!Gu<W&+&M81*;JktmSG}2mrLF<ShfnAwGu`Efji_aL1Ck+%KfEe{M#ykZOap0j``k(Ds4TQ_o;0Hoji3k2LupA$;8DFg_#ID-4+wloe*CK|S%4hlD}#2|8A1(F6Nu>B?PS*gz(JlNVb~P)A|Ac9XKSW)QgHwi^gjyO!6HFC94Pd9KJ@t$;=gF_a3Yq-Hq)>aH;x&N$2SBvI&0F%YHk$U8#Pv(?bwqT^_9oNzwt7l>5tn9xYRj93D8Kk"
        b"KKgF}t{@b_GnYiQ2-Yw(nqZ#{_K~Gfa3r3}6)+T9ooHBlsjJqdhImq6fanY+qvZ66eu8AKv0Cm>_B!<iya)B*?vOE!bsKxsEpH&`<OZ!GDRl^k69D46|A#F9NZX8J1K5UB7-F$`vm=nge5)Y8S$gQROwF2MpKIh{R`{ugyh}pr!yg4*=^%H+EeC)PVP&7<M3zZ}zO09)NdPp5)auVI=klXM7Jb+<V4RFyTdy`vJ;}TJrSMG_I}AMYfw`|KgZ@)M=80giE)&!8<bsOm%dz!N#bA*R$Yig{F;i5+xL5Q(Y5%@xkfl}%Sy{gp!4{=jIP$mt7?<!}BBI+7P+zV3TTrx1OUF9RA)X!qq04p1TEzkG?<LKrr5Q}fi^x?(be%%3+|h_lvNr-)yW1G&$#CzWv}_=Vbi9+~Bu%9O@~JwvTY0uvWB;i3|I-aAVvVcXYfSP2pP6x%L8~1sIISP~s_G|uE8*w*01avI>xU*_"
        b"YYihh{%hJB?~=XlZH}hYG`{6-C<ewEqhV83E`PdepOZ_hB~dvUri-8rh<&QJLk)mPJc%f#GG<qKrXMPtKeM4%tu`4oFfjYfJnopqX{{}Fsm}}a`R<>Di?J>XIC=Y1nvSawqQ~K{DM$QYm0*t^FjvjY3nke<e&N_-1`|c`V&6zLcR*9q_aZUGacYyXD($SHh}|1XPFE+v<WvmC;k({{!#Da=54cO)XphNbR+Gk#6WI9IUsBCzzD+GlNQuy09!~A%F<^K}-ci1>#74wZV{e5IIpC=zqPDgQ8}4$PZpke5-n?Py&D$c1Op-?v!0!@rSI~%E<9GHXdbqK?^X~jy!{A~A4H)(2QHGyNah4gDbGC(T_sn0+(k*m3&>`;%vVA>zw1+H45;`(r$K<D;|L%_J4i8YiNmdWiu?n`j(=6xE#rYCxmTox7)qNI+)L|qL-zY>f@NT#w{T4Bvh2!WvBw7`67>Ao>!CZz{+lFpf"
        b"U@H+x4C1UKQRGVjogVY0%9P0txc`>5&ZLGNzfm8Q=9!wq#JBx9HA?g3YZLt&)$UO2y?#iuLYc2LWCm4pmN8@qhEuN&OFpnAE@fKOLP7+>6#eEcJs>L|Z4M^f(VFzU)>}~DXum+AL4Z)UDQ6xg`7a<hYjtoZW_PY`6ib9SODd%ANXibOq#e~^A2s;YUXFYzS1V;<NnJC;b1%f%friXJOpzSCyT$(hvAdIL{oc_cVb35+{RyVxgg^v=2zLIS;W@&ehdbJ}busDHg0nK6(TDF?ZKR(B+Zu|9o^jntd_q>Yp&Y~1t}Rr~3BR#&It}`8DF`t^8U1i$P0f{Pj;nKxNe<tL@tpx_B+MN?JFGz14ojmOM<by>O)rXmRf~9JSmcK)lP{7E&U4L@JTE?R6Krz^XOV!FI7(-XAZVnp#zG6BHoL>8JR5H0G@dZt5gX?7o=8mlnI0lUU_{^3AB5H3!=RsF|1z5W+E!2ng*D*d"
        b"vK5*`1zgz(OR!0ZJd<?IHM&qd=XR!|_^zn<6oN8}83{LUp)J76QXbyG%J>wNUMD)vGh(+F(_@Oi!%R?v;RNHPcr%vc7u3G}0on+I7jN2Q^8m^yNN6pfP-<Ji)7n!Cg;#?6w{8O(qz0ugk`=KhVDUGnks!0@;-B=Q5AFsYT{6qC;np^2PoOhc;}r<5`n|tEjrRF-<!x2+iV;#JDl28{p1vNumFXo&KT%L%YZT!%#y>#zd!<Ym24W<(FWCU1H|dPe#1AS1S>So5fnC4+GL%0f{lMypu#~*X6-4|&hz!tD^6J$23+#o6(MOiS^DLuM9bZ*7%D&$Ei*-#BR;uG-7^qswLH-A1G3HFljscQ{PzC6a_79Tf2Q?{8=<7YT-CH+YDjqc8f4h{cx1{A`|K3;Q3*RB`UfBIvC+I@&fct>gE>tg913h<{(zrhTW3Ovz4GSL=`b=&Lidqf1^2UF0xlEJwcyE5lq`Sk0QY-hS"
        b"TCe6+tIj99nb2VoSxHO*EVKSz8>?*t-V^{gVR+;|fk2^5CT6Eo`GtwBPOMyI(R6U_WlVr}F{N6?7%_I{>BilbRAk2q0QrYA)Z=j+y0_33I!T{W#k{)jgL|;cB64J77XrT2<}#eB<U{diVWkQ`qyH84Z*lv_iBkTwH#2fq{I3JieA%%-vX=%akEmDe0e3n3em8T#k#*exJrx`&UHbep`S<6A?ZvOV!jBzQZAPe~`b$Sf&*{em$QMXmR#fJ6m4Z9+xd|Ik<m>87Ef|AIsdBUE$a(D;eBMV9RyvqIeD8B23c;FO#9+8mO8R}coOLYCIPV}6udh42Gvc07(@NRM+n=kJsxu&0un3>{E7)HGMh$}F<n5lzPGOR7z0i=B$zh*w`Q?}^q=eKzR5-!QMA_)lr8<f^#4TiH#9LV}KzixN8|x1u)bzjDu3`qG@Q<Yq<jv=6B@ZHZ)AW*t)0FqwV+Cg3d_E{k@ux)E-%q=n"
        b"(P*TjqHf6(7_6h!uBSvc+}!}9kW~J*(zyunYJco-Fm|Tmyp_{%6?LIDsLgOB6~A!Ub;0+jnR_|w^^936yh%hSdACoqnZ@8vrV)&Jd4z26C$=}I33#NcL-Wwn=;&$QJw<&z+B3Nd2ui+cGi{DT$S3p&x%8Vcj;g^YscN$BrYAnR?DMRRhr8G7eS|FsB<x3$jAdi>So#kagoZX*iji8)PKWJ<D4&-IF1$2b3-n!|Mzb~C!RY_J+&?Cfy8iTw-lr|qN$OwGxM}38Kr;=@<`ItS)1S?vR?HlgD=fNpi?Aj@a2_lYQDi0ZkbnDlZoQS+cBW}FncvqZdIWTK!*tC(@kHmGs8VmARUv|DDyUALqi_GQz!^MW8oAt{fpxCUk+KDvxwNfsQBuhKSr5R-Z8VJJ2WNES*httFz|-s(2I*Dcq|kCs<q&Mo2~-nI^-D7SbPt3%)NDxKw;$J?^GNS8hZBt6Sr7Si>QmvI`b?ok"
        b"kpqZ>Eo9{tGr2WRDv`+PZZo03_hX!U1+llFL#<M8)a~3p7z<OhC_4_2w2NdH0KX>HnHn{3oQ}T(&K?#|S^nqO$HjL0s}ReC_0~BNn--TumW81)Mg0BoJj42p$w+hiGVdO>j4Ay)chj1z_~k<rjBBKUvaX5r>;+>daSJ>W+RLK=A~|%<*x!Vn@dZ(qcK)+Z-Og|rD8e*XOT~EW5jNoSfzra&B6k2Fu|QI#DK!Z~=67&%*1J(>VDiN}8p@Vjk$4b{F?<XqO{@(eFEyhxC#_#H3*Zl8YpgaFe57+gM7vh1w{H=b`uu2&4$eJk=otq2wfvn)jLF4I_3oa{CI;NFF`-;Yt7&rGyUTh<s>yJ%ay@NWr=A_|${io-TO-m>gUQJ{clPGBpAA7MDR4j7rxjCDB?9MuGsJIAK-)E-kt0yy!G9P!Uc(*e>ngZPi}HBuoNOy`b{<FO<f>0O4NM=XhqzJtMJ#MjJ-BV)0=c$G"
        b"MlTvC!Y^>yd9v7<{2=ArD|%UF?`d4ndPf0dsVMS?sAewjU;Ro4ZkEA)+{`&%Cv=UfqMMijzRP0vo>201>{^35pbarkz<{yNm*6l8wqJ)%41JT_eSSzsfjhC|G9JUIQD+w*hrmMY5KI>gu}~3z-J!FPL>qarrq4a%$=K5tI7cj6&w2bwcAL7cQ(KZiU*W)fUXif#w{E14-%v$w8)H7jfD-e4FTQTZhs^4W)4NTTrwvJ5(SHfCu67q7tt~l!r`eIN=S0=~dGUIdN3l;WL?DzBF;0U%!n^}h`Lg>2M<6a(H6&qBrv8(lnAv(<yW2JiKRR`&Y-QC}qkJ$&lxbMG>SFU{4n3s|9XAN+uxB|aqB%P=GZWF7#~b8)K99M(`k6dJH0>hs3ZEi++46_#6`R^MA&UfoYh8|PZ?4Lqs_L3s{Ne-M7B}pc;e(O%RJtZH+XX&uGf;}PAS8Vg(P^IHZ2EPUxUaI7R)j3~YB4Ct"
        b"$Z7oW1h{3?)_4$?Z_Y&j26I<$cNp(D-o2_)M}ctk9{&0YPnFj~NgjpsSVyDqN{p%pE!f8M8L|^+5oZ(|Ua=|h63AE10-aMsCB`@hPM&Y_jOhEz=yshQ)LFYDjLd&KQfkH8wnx%1!dCYP6Zs$>yg;Dm20y!tiC3@uf>3~!mlT4&hSOuj@yt_y|68a)BRoJKw=FGcN%chiUG~ctf_e8KKXof8(ou?&QP7)xD}WD5Gv#>pq3E#3;zZu8v!7acoMn5AlvA_W21^ah<fhfm_EvYoucR8r>Ey(I7Q6=@u&^^Z8#{YR#IPGAlZ)y?qNV)ka~`ls$_TayBgst`tFJ{(6SCwE*J;2qtZbPP=$!OGC1iJyBSjsNQ7oHJclmWOJ5jZ;0{4(9#q5aruQOA;{fd`o`evqj3g#6*tv^qq@{)U?Kj6P)A)vveDio&Dj(Swlf^A9<&(Fi1aMQgstWH6j7lZGj5^>_0#M014N!9Tm"
        b"6iGW()wBabk@>!NpDtlqlW}L5qC*`OwC;VBQjT56aS|-F0|@3{p*JuTrHW>{YOx`BFSkqiLeR9P1QZexO7O6QQ`4z%er7F(XxX-Yn!L&uHv@MOJAu27DA?{sBBjzz#ykmd{a?r=TW5m1{-TJtru7PV0=+rcw<GCC(;0Hl)}J-A6ofI?vziT7P65-4G<b?SwVBTJ=guk!n4Mc}s}7vXa8{NU&$hv1&IJ+Gh$;j?wx54I%)6*C<EoolQcdsToe}Hr5F}uX=v8Rq**js34-5Lhabn>PFpy(GpxY?$LX5tPxwxTWktsQb?#5nmSeHZthu+`Zk~WlqqbW8}<MBU6-5(1K5_Zo4=GRm7D6_d(Bo78bzoC0r7r>w9d2VdD137>R-n^H2&^im*n%jGfw#rt3=vK~K2-@Er7#uJx;^4Y5RU}aR^L@u1`nN`4Zd-o5FC!CV4aV_%K{3QE{^`q{<Gnx<9L9S`UQG}c#yg8K"
        b"FDobEMV>8PFFJmZ_1nXLtk(J+12#|X&1T=R_LGpBNf=E?a8^+pW#m{{j-LtF5j<)+<r^qNc0~OF_N{On&n~nc0q7o28tFAMyQIxYydrnPpmB%Zk>}3)h313p2ZKV*`#qyFh5;JgSKr8oZ}ivll;KEpH_Ja3GCxCs(&Pz|0H3}u{rJt%DO=WiQnHy=o6NxFRguwD{8R2>D+G&&!gH2PN_ulSle=bxjJMez17yxbrJwfGNbIS?q9ZMs!h_tiRkI4lMyD^7KPN?F*0gF^ml0-p>8&vAlrHOzT~h|R0rB%4r`pr_L%kn5)E2nu3IpU!Y`ky0j|Y7)@-%dgiVHQ%ME6rkYh`;d$Cp|yyqXg@6TYjY?EEcNwRiASn1BJrQ4i5d-Tp2KsE#xs^n_u@h3(Bj10&GvYybWoYq>vX{F^8?w#h)_0Z%ZNwAoLNI?}+ECWQyec@~#~c<R|!IF*&o1K<`#AnnP~<;44;jSt%Z"
        b"zRsE9gJ+0C45dh+`fW#1)9P+vBcpCd_D*ow==1uQ<M>y>t}ME>Tpl6}suAwU)%OU^LDVMn{=qOM^0Q)fY<#awTs+&}qQ-Cu)31p4Wtt9@AUUS(Vj}{!dAQHv4czFjk+Qbb1nwgOLU|$is;XK_T}LXCIflDsRAEcV!N=p09VR7v0W}L*T5r}w-e-G<GW<on43x60$*29AH23z>D*0i{fN~%2ubiJ_1PR^huz?1jEQ&JfP3;Sd!#ZUy783f<?{CJLw(St;MGsyTBMBVJzT5rEmyL0MRe>G>EC)gUO$iR~t5z^SE{Jp#z<359&IZ}}%EX`KTw;G#-Y$yv_j}flMdVVpGH4jq#yt1e>^tIet4y*vYRd}!0VStG)yDv#&MBbYT6H3@)k(r+;c#SP=hT<rjiW{z&P9qLFD;3xEXhh<XH5O3mugS7)BecESD{oEn!UE%MCn07RDJN3`YP-RR0ZV}-Wo(Hl_&@%fw$GF"
        b"^yb}_*=HsWs0NS*bliI=*8K*;;{N>a^4~K+@vedcqv~bEZqTqaRKTj!I<%wZ1O#BUDe2HfVVpHV=0l5he-QXjQ^2hQK<a+DQFG_wOLERc6s4v9nC=g7OMH*?0@9H}#}Jl6r|G5@pyX?XcqAskSx2-67#V^hKTU6<anl^Tayf!b{dy`p)`s@bTVPRJSrdV`Y}S}^U!%$3l_sPKD>1o&hhs}<%XXz$1k6J{+ui?n+Hvdoz{mzC6i4@O++)Op-#z#|o>0-B+;J5?2W7!}_sv2kw<=5b>8yu8Oola+;EDek2M>FteCq-XM#WV~NNS$1|2~qhl84+6viVFX&dpm(C^H#1bvSAnCsr|oQOrE#C@sAd3=^-SBUpdHz_n<?(F!T|+_RGIvp<;&092`UdszX(RFd$_a2MwrWIVU)ZG+J~>bMtmbq@Rm2V%*myd4I68imj4n%fZ0F;sqk355;dKNUV-Tgwh)tOZsZASO~7"
        b"ZO3H89-N4tKz=Q7{tvgPFdsER`rK0dkVQTNe@^ye7_MZ{MRhNU>G|1wI>O^fDkjLU22tR&A-x6d-C6LPC~~SEd;aV>e&QlY*%MJ;lAF&6oo8J<A5E5v)s)m?|AO=Ty*3&Pza7$<a@mZN6JHLj+icxg{}8(Yjf5*3BP4m#hy8B9J475*a)7;DwSWYH<(FU}py3hs7;vA7+T>?S2QzB<TC4A^jPf>eFND2Z-y}wDp?$4U>BVC%xq6}2lxlwC3yUx>ZuDJDZ&9F{O3T49Tw&3wP?;-)b|UbcKSM5N*ZAhWtodl9hpVOm7Q8=Md;*JbXuX3!0jaFMedD6x?94xCRl*HhzTw*Z)JmukYYY2y|CV3QQ_)*vx47;X#`@clPv&ki8YY8(`?^f<;OAu&nwfyi`Ig&d+rLHk3abAx4m8Bxjm8jZHj*o~&lZ`;@=#a}>r!?adrT<iE_GKqQye4dKo9QBZ3FOCvr(MC(WiPH"
        b"L0=4YS1mY`^$IcuuAU=7Tf0Mn^F|g$SK@m-?cy2Ed5id0be{c#Wa9L(x@0XTbx{V^l<dVShRJ8;D_kR{L{DQ=oxH^>yU3a+_ruK6xpu1rgkxE*k~amjicgxvq;$uZ$YVu`-N_b$oF!2JfjE>7SR3hB*IG{P?nK^``S8D?-zHekP?qJW0AZ29BVYe5qa%8A=xv=bH`7B7>c)}V%N%<qfWM_vgN|1Z8F_OPof}sAm}WhV^GsylF<+&0D6O|O#BlM|Fk0G#PbdthR~V9c=S(JBzgU+N3q5msbIZ{b?k=obzoZ`{hcqUhQ=>wvx3d5<XYutqNqmr(l~aBuJW<gl5T%!He^>gfhEMJSn4J%EF!KQ+5*e)U`6<A2F==<BS<WI<fOKfiN>4kujlp-gi|a(;&cuwR=z#ex(VD2-@KIz?@8#;UY%-{O-ZD<v{NOY6*{Cv>Do>-LvcNGMsV2w6t4Q&RoEvX`sbmTE`A?69"
        b"<+a3nE?Z4EcK^u~;PTp~gYuL}RMQEg+_iE{8=k8g0y7Q~Ka=Srbt(s`{&T1AQBO!E`8LMdJ(%_W(XuZ`K?DKY&A5nA@FeaQsUyn|BDsC6Jg;_}T|xXd#<ow7ruMv=m|IJ1NU)A_n`wH=;_B0I3)TO!@fA9f7~9i^O7(8k|N4$Cj<r9<&Z_4B1wLHop2ypSxjelLP;YF0dcD&O;mGbdu^=ev@gAGg+pI{cxY^V&Fm|Bs<VV??Jj%8w(fF)XDn;c2L#D0(c<1$Mwy1LHq(6KK8tUwsODgUGIK?i!pA5LD6g?5O)rGyE7E;67c+RM703A)R!x$U1>&`;9pTp}ILw#?OMij^x1X+lHi?Af@S0jiu|7;~yn3K9SOAC9EOr-gTe*QC`iNG11<5Dcz8Oyo-t9n8CRyL5({9l;sc!gBT+!(2WR_G$(^5uUoA@#VWBFh#!6=Z=|gVaGf2<NTQ;r)e=H5!}I!c?IP>`&Oa"
        b"TQggNtDn2h@e8=*#7A~-##YB7holJk@tZsr$r*b4If~1}2-09DoHTMxnua?}K!*aovQRLWC!cdu2nn5irC527B<eH7kqjeg-I{OJQKfub_^{%^AgY|XWvf^8a`O2Y^o%N_p;LmvUikqOo$D}e#dXItG$TJ~(Y%$L_?VwDdRw?f;uSkvkas>3VKPJiV<2mhO@O$QOxK-E2DCmZUgCjCbN5+T8bAh$c4l5-WGl6Q7Gm=Ls>|4gN8YcNfF%}{4tww^?0}X=l_s7N$YK9l{s5ZXaPZ48PXfJH)2shgB2^b3s^IFY1h}Soxxe*nszg;BrvQ5v=JKNU*U$YvzgbZvntryvs=JzZ&A^N0(u}Dq)jhiNauZ*(`_)FMH+LMCM2s0xPa~l?H=3Cv6~_+UVGi(Fu3EXUnp&+k3+8{G1$l-6GUrwOVo@Kf2pUH(b$rjCx~o1j88=zwoKVrn2Vq3i2-z}yrYuSB+NAeHfl^p5"
        b"NpJJb1)P<fx+(tvDw_6!)>O&dbma(hnrAiaQl>?fX_+kRdIBpJCyL#|a(1H*e#s|>H*-9h{<wn&DHci-x;_t)naNqWaE<Yik+?%cfa#~Z$I7Hu@(-Ir7nt4Q_4=K|CHZ?*iCjQ0a~az@k>APBWUSz{D?il{JV0;RVw9_k7TZhXSd+}MlW($UuU$D;bQ?J&QqQ0pc9|txAP>FE_fIeN51ZZsk66W`po^4_CgXHYZ!o*f5QMspNT6eTt#25eGy`6`iK8zLgwW*WO5FLmM;6)IsC7?MtD`aKu-l#!=_mVhWvrp0u=OU_tkD;BUodI7r(@bbo#wcm$CH4VlYTYC^d}RB1(~K!n5!0qZ!%;KIRJmlGlNX?YLdAb41MA$bPtVzor>I1#M6Vzpv(3EE8}!=Tb_BDJKRO4vs9Qw<4OK5Ytm^|(&&k`>+BJ)m?EEd$K-5kd>F#3asB2~WR(IRLRd|ZX}F(7Q_*E@F&;tM"
        b"yO#{1w^&7u&<PUY#(;7z*uG+5UohPK!cTyQ^9bM!i4mlzdH!%8)nG(p9R$D7I`S|7I2I3zXc)O*rUpXPK5>%Zj&Z%l`Kt8Hs};QAfLAyCL(WE@Su}>@PE=n}_Vz&m8niNwA3e$NCZtT2_h0}3047ZKK0JS%00HkswY35OVoF<YvBYQl0ssI200dcD"
    ),
}

if __name__=="__main__":
    check()
