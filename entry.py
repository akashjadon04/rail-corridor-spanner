"""Deterministic peak spanner with demand-weighted corridor additions."""
import json, sys, os
# Keep numerical work predictable within the contest runtime limit.
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
import networkx as nx
from scipy.spatial import cKDTree, distance_matrix
from scipy.sparse import csr_matrix

def design(city, stretch=3.0, target=.76, sample=1100, reach=25):
    peaks=np.asarray(city['peaks'],float)
    people=np.asarray(city['people'],float)
    xy=people[:,:2]; weights=people[:,2]; n=len(peaks)
    # Estimate local population concentration without using city identities.
    poptree=cKDTree(xy)
    local=[weights[ix].sum() for ix in poptree.query_ball_point(xy,3.0)]
    concentration=float(np.average(local,weights=weights))/1e6
    coverage=.710+.035*float(np.clip((concentration-.120)/.080,0,1))-.165*float(np.clip((.115-concentration)/.020,0,1))
    target=coverage+.006
    nodes=peaks.tolist(); links=set()
    D=distance_matrix(peaks,peaks)
    paths=np.full((n,n),np.inf);np.fill_diagonal(paths,0)
    def add(i,j):
        links.add(tuple(sorted((int(i),int(j)))))
    def peak(i,j):
        add(i,j); w=D[i,j]
        paths[:]=np.minimum(paths,np.minimum(paths[:,i,None]+w+paths[None,j,:],paths[:,j,None]+w+paths[None,i,:]))
    for w,i,j in sorted((D[i,j],i,j) for i in range(n) for j in range(i)):
        if paths[i,j]>stretch*w:peak(i,j)
    g=nx.Graph();g.add_nodes_from(range(n));g.add_edges_from(links)
    while True:
        bridges=list(nx.bridges(g))
        if not bridges:break
        u,v=bridges[0];g.remove_edge(u,v)
        a=set(nx.node_connected_component(g,u));b=set(range(n))-a
        g.add_edge(u,v)
        _,i,j=min((D[i,j],i,j) for i in a for j in b if not g.has_edge(i,j))
        peak(i,j);g.add_edge(i,j)
    # Add shortcuts by total improvement in normalized peak-to-peak travel per km.
    iu=np.triu_indices(n,1)
    denominators=D[iu]
    for _ in range(n*2):
        current=np.mean(paths[iu]/denominators)
        if current<=1.32: break
        options=[]
        for i in range(n):
            for j in range(i):
                if (j,i) in links: continue
                w=D[i,j]
                alt=np.minimum(paths, np.minimum(paths[:,i,None]+w+paths[None,j,:], paths[:,j,None]+w+paths[None,i,:]))
                gain=np.sum((paths[iu]-alt[iu])/denominators)
                options.append((gain/max(w,0.01),i,j))
        if not options: break
        gain,i,j=max(options)
        if gain<=1e-8: break
        peak(i,j)
        g.add_edge(i,j)
    tree=cKDTree(xy)
    def hits(p,q):
        p=np.asarray(p);q=np.asarray(q);v=q-p;v2=float(v@v)
        ix=np.asarray(tree.query_ball_point((p+q)/2,np.sqrt(v2)/2+1.00001),int)
        if not len(ix):return ix
        t=np.clip(((xy[ix]-p)@v)/v2,0,1) if v2 else np.zeros(len(ix))
        return ix[np.sum((xy[ix]-p-t[:,None]*v)**2,axis=1)<=0.998**2]
    covered=np.zeros(len(xy),bool)
    for i,j in links:covered[hits(nodes[i],nodes[j])]=True
    rng=np.random.default_rng(731)
    k=min(sample,len(xy))
    prob=.8*weights/weights.sum()+.2/len(xy)
    chosen=np.sort(rng.choice(len(xy),k,replace=False,p=prob))
    cand=xy[chosen]; ct=cKDTree(cand)
    pairs=sorted(ct.query_pairs(reach))
    seg=[]; lengths=[]; rows=[];cols=[]
    for a,b in pairs:
        d=float(np.linalg.norm(cand[a]-cand[b]))
        if d<1:continue
        h=hits(cand[a],cand[b])
        if not len(h):continue
        r=len(seg);seg.append((a,b));lengths.append(d)
        rows.extend([r]*len(h));cols.extend(h.tolist())
    M=csr_matrix((np.ones(len(rows),dtype=np.float32),(rows,cols)),shape=(len(seg),len(xy)))
    pairs=np.asarray(seg,dtype=int);lengths=np.asarray(lengths)
    node_map={tuple(p):i for i,p in enumerate(nodes)}
    # Attach new corridors to the nearest point on an existing segment.
    def nearest_segments():
        edges=sorted(links)
        p=np.asarray([nodes[a] for a,b in edges]);q=np.asarray([nodes[b] for a,b in edges])
        v=q-p; vv=np.maximum(np.sum(v*v,axis=1),1e-12)
        t=np.clip(np.einsum('cei,ei->ce',cand[:,None,:]-p[None,:,:],v)/vv,0,1)
        proj=p[None,:,:]+t[:,:,None]*v[None,:,:]
        ds=np.sum((cand[:,None,:]-proj)**2,axis=2)
        ix=np.argmin(ds,axis=1); row=np.arange(len(cand))
        return np.sqrt(ds[row,ix]),[edges[j] for j in ix],t[row,ix],proj[row,ix]
    def node(p):
        key=tuple(p)
        if key not in node_map:
            node_map[key]=len(nodes);nodes.append(list(p))
        return node_map[key]
    for _ in range(300):
        if weights[covered].sum()/weights.sum()>=target or not len(seg):break
        nearest,edges,ts,projections=nearest_segments()
        gain=M@(weights*(~covered))
        a,b=pairs[:,0],pairs[:,1]
        cost=lengths+np.minimum(nearest[a],nearest[b])
        merit=gain/np.maximum(cost,.01)**.95
        z=int(np.argmax(merit))
        if merit[z]<=0:break
        a,b=map(int,pairs[z])
        if nearest[a]>nearest[b]:a,b=b,a
        u,v=edges[a]
        if ts[a]<1e-8:anchor=u
        elif ts[a]>1-1e-8:anchor=v
        else:
            anchor=node(projections[a])
            links.remove((u,v))
            if anchor!=u:add(u,anchor)
            if anchor!=v:add(anchor,v)
        ia=node(cand[a]);ib=node(cand[b])
        if anchor!=ia:
            add(anchor,ia);covered[hits(nodes[anchor],nodes[ia])]=True
        if ia!=ib:add(ia,ib)
        covered[hits(cand[a],cand[b])]=True
    net=prune(nodes,links,n,xy,weights,tree,coverage=coverage,detour=1.36)
    net=refine(straighten(net,n,xy,weights,tree,coverage),n,xy,weights,tree,coverage)
    # Re-evaluate redundancy after geometry has moved the junctions.
    net=prune(net['nodes'],{tuple(e) for e in net['links']},n,xy,weights,tree,coverage,detour=1.39)
    net=steiner_refine(coordinate_refine(refine(net,n,xy,weights,tree,coverage),n,xy,weights,tree,coverage),n,xy,weights,tree,coverage)
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import shortest_path
    P=np.asarray(net['nodes']); E=np.asarray(net['links'],dtype=int)
    w=np.linalg.norm(P[E[:,0]]-P[E[:,1]],axis=1)
    mat=coo_matrix((np.r_[w,w],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(P),len(P))).tocsr()
    d=shortest_path(mat,directed=False,indices=np.arange(n))[:,:n]
    ij=np.triu_indices(n,1); eu=distance_matrix(P[:n],P[:n])
    limit=min(1.405,float(np.mean(d[ij]/eu[ij]))+.005)
    net=prune(net['nodes'],{tuple(e) for e in net['links']},n,xy,weights,tree,coverage,detour=limit)
    return coordinate_refine(net,n,xy,weights,tree,coverage)

def prune(nodes, links, n, xy, weights, tree, coverage, detour):
    from scipy.sparse.csgraph import shortest_path
    from scipy.sparse import coo_matrix
    P=np.asarray(nodes); E=sorted(links); m=len(P)
    def hits(a,b):
        p,q=P[a],P[b];v=q-p;v2=float(v@v)
        ix=np.asarray(tree.query_ball_point((p+q)/2,np.sqrt(v2)/2+1.00001),int)
        t=np.clip(((xy[ix]-p)@v)/v2,0,1) if v2 else np.zeros(len(ix))
        return ix[np.sum((xy[ix]-p-t[:,None]*v)**2,axis=1)<=0.998**2]
    H=[hits(a,b) for a,b in E]
    count=np.zeros(len(xy),int)
    for h in H:count[h]+=1
    total=weights.sum()
    lengths=np.array([np.linalg.norm(P[a]-P[b]) for a,b in E])
    active=np.ones(len(E),bool)
    peakdist=distance_matrix(P[:n],P[:n]);iu=np.triu_indices(n,1)
    def metrics():
        ee=np.asarray(E,dtype=int)[active]; ll=lengths[active]
        mat=coo_matrix((np.r_[ll,ll],(np.r_[ee[:,0],ee[:,1]],np.r_[ee[:,1],ee[:,0]])),shape=(m,m)).tocsr()
        d=shortest_path(mat,directed=False,indices=np.arange(n))
        if not np.isfinite(d[0,np.unique(ee)]).all():return False
        d=d[:,:n]
        if not np.isfinite(d).all():return False
        if np.mean(d[iu]/peakdist[iu])>detour:return False
        # A bridge affects service only when both sides contain a peak.
        g=nx.Graph();g.add_nodes_from(range(m));g.add_edges_from(ee)
        bridges=list(nx.bridges(g));g.remove_edges_from(bridges)
        part={v:i for i,c in enumerate(nx.connected_components(g)) for v in c}
        tree_g=nx.Graph();tree_g.add_nodes_from(set(part.values()))
        for a,b in bridges:tree_g.add_edge(part[a],part[b],length=float(np.linalg.norm(P[a]-P[b])))
        marked={part[i] for i in range(n)}; cut=0.
        for a,b in list(tree_g.edges):
            w=tree_g[a][b]['length'];tree_g.remove_edge(a,b)
            side=nx.node_connected_component(tree_g,a)
            if marked.intersection(side) and marked.difference(side):cut+=w
            tree_g.add_edge(a,b,length=w)
        return cut/ll.sum()<.027
    for i in np.argsort(-lengths,kind='stable'):
        h=H[i]
        if weights[h[count[h]==1]].sum()/total > weights[count>0].sum()/total-coverage:continue
        active[i]=False
        if metrics():count[h]-=1
        else:active[i]=True
    return {'nodes':nodes,'links':[list(e) for e,on in zip(E,active) if on],'peaks':list(range(n))}
def straighten(net,n,xy,weights,tree,coverage):
    P=np.asarray(net['nodes']); g=nx.Graph()
    g.add_edges_from(net['links'])
    def hits(a,b):
        p,q=P[a],P[b];v=q-p;v2=float(v@v)
        ix=np.asarray(tree.query_ball_point((p+q)/2,np.sqrt(v2)/2+1.00001),int)
        t=np.clip(((xy[ix]-p)@v)/v2,0,1) if v2 else np.zeros(len(ix))
        return ix[np.sum((xy[ix]-p-t[:,None]*v)**2,axis=1)<=0.998**2]
    def edge(a,b):return tuple(sorted((a,b)))
    H={edge(a,b):hits(a,b) for a,b in g.edges()}
    count=np.zeros(len(xy),int)
    for h in H.values():count[h]+=1
    def cut_fraction():
        br=list(nx.bridges(g));h=g.copy();h.remove_edges_from(br)
        parts={v:i for i,c in enumerate(nx.connected_components(h)) for v in c}
        t=nx.Graph()
        for a,b in br:t.add_edge(parts[a],parts[b],length=float(np.linalg.norm(P[a]-P[b])))
        marked={parts[i] for i in range(n)}
        cut=0.
        for a,b in list(t.edges()):
            w=t[a][b]['length'];t.remove_edge(a,b)
            side=nx.node_connected_component(t,a)
            if marked.intersection(side) and marked.difference(side):cut+=w
            t.add_edge(a,b,length=w)
        length=sum(float(np.linalg.norm(P[a]-P[b])) for a,b in g.edges())
        return cut/length
    total=weights.sum()
    for _ in range(10):
        options=[]
        for v in list(g):
            if v<n or g.degree(v)!=2:continue
            a,b=sorted(g[v])
            saving=np.linalg.norm(P[a]-P[v])+np.linalg.norm(P[v]-P[b])-np.linalg.norm(P[a]-P[b])
            options.append((-saving,v,a,b))
        changed=False
        for neg,v,a,b in sorted(options):
            if neg>=-1e-5 or g.degree(v)!=2 or set(g[v])!={a,b}:continue
            old1,old2=edge(a,v),edge(v,b);new=edge(a,b)
            if old1 not in H or old2 not in H:continue
            h=H.get(new)
            if h is None:h=hits(a,b)
            count[H[old1]]-=1;count[H[old2]]-=1
            if new not in H:count[h]+=1
            good=weights[count>0].sum()/total>=coverage
            g.remove_node(v)
            existed=new in H
            if not existed:g.add_edge(a,b)
            if good and cut_fraction()<.027:
                del H[old1];del H[old2]
                if not existed:H[new]=h
                changed=True
            else:
                g.add_node(v);g.add_edges_from([(a,v),(v,b)])
                if not existed:g.remove_edge(a,b)
                count[H[old1]]+=1;count[H[old2]]+=1
                if not existed:count[h]-=1
        if not changed:break
    return {'nodes':net['nodes'],'links':[list(e) for e in sorted(H)],'peaks':net['peaks']}
def refine(net,n,xy,weights,tree,coverage):
    """Constrained geometric shortening with a coverage-preserving line search."""
    P=np.array(net['nodes'],dtype=float)
    E=[tuple(e) for e in net['links']]
    g=nx.Graph();g.add_edges_from(E)
    def hits(p,q):
        v=q-p; vv=float(v@v)
        ix=np.asarray(tree.query_ball_point((p+q)/2,np.sqrt(vv)/2+1.00001),int)
        t=np.clip(((xy[ix]-p)@v)/vv,0,1) if vv else np.zeros(len(ix))
        return ix[np.sum((xy[ix]-p-t[:,None]*v)**2,axis=1)<=0.998**2]
    def key(a,b):return tuple(sorted((a,b)))
    H={key(a,b):hits(P[a],P[b]) for a,b in E}
    count=np.zeros(len(xy),int)
    for h in H.values():count[h]+=1
    required=coverage*weights.sum()
    for _ in range(8):
        changed=False
        for i in sorted(g):
            if i<n or g.degree(i)<1:continue
            nb=sorted(g[i]); Q=P[nb]; old=P[i].copy()
            oldlen=np.linalg.norm(Q-old,axis=1).sum()
            oldhits=[H[key(i,j)] for j in nb]
            for h in oldhits:count[h]-=1
            base=weights[count>0].sum()
            def trial(p):
                length=np.linalg.norm(Q-p,axis=1).sum()
                if length>=oldlen-1e-6:return None
                hs=[hits(p,q) for q in Q]
                union=np.unique(np.concatenate(hs))
                if base+weights[union[count[union]==0]].sum()+1e-8<required:return None
                return length,hs
            med=old.copy()
            for it in range(20):
                d=np.maximum(np.linalg.norm(Q-med,axis=1),1e-5)
                med=np.sum(Q/d[:,None],axis=0)/np.sum(1/d)
            best=None; bestp=old
            t=trial(med)
            if t is not None:best=t;bestp=med
            else:
                lo=0.;hi=1.
                for step in range(10):
                    f=(lo+hi)/2; p=old+f*(med-old); t=trial(p)
                    if t is not None:
                        lo=f
                        if best is None or t[0]<best[0]:best=t;bestp=p
                    else:hi=f
            if best is not None:
                P[i]=bestp
                for j,h in zip(nb,best[1]):H[key(i,j)]=h;count[h]+=1
                changed=True
            else:
                for h in oldhits:count[h]+=1
        if not changed:break
    return {'nodes':P.tolist(),'links':net['links'],'peaks':net['peaks']}

def coordinate_refine(net,n,xy,weights,tree,coverage):
    """Explore off-axis junction moves while preserving weighted coverage."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import shortest_path
    P=np.array(net['nodes'],dtype=float)
    E=[tuple(e) for e in net['links']]
    g=nx.Graph();g.add_edges_from(E)
    def key(a,b):return tuple(sorted((a,b)))
    def hits(p,q):
        v=q-p; vv=float(v@v)
        ix=np.asarray(tree.query_ball_point((p+q)/2,np.sqrt(vv)/2+1.00001),int)
        t=np.clip(((xy[ix]-p)@v)/vv,0,1) if vv else np.zeros(len(ix))
        return ix[np.sum((xy[ix]-p-t[:,None]*v)**2,axis=1)<=0.998**2]
    def detour():
        a=np.asarray(E,dtype=int)
        w=np.linalg.norm(P[a[:,0]]-P[a[:,1]],axis=1)
        m=coo_matrix((np.r_[w,w],(np.r_[a[:,0],a[:,1]],np.r_[a[:,1],a[:,0]])),shape=(len(P),len(P))).tocsr()
        d=shortest_path(m,directed=False,indices=np.arange(n))[:,:n]
        eu=distance_matrix(P[:n],P[:n]);ij=np.triu_indices(n,1)
        return float(np.mean(d[ij]/eu[ij]))
    H={key(a,b):hits(P[a],P[b]) for a,b in E}
    count=np.zeros(len(xy),int)
    for h in H.values():count[h]+=1
    required=coverage*weights.sum()
    initial_detour=detour()
    def cut_share():
        bridges=list(nx.bridges(g)); h=g.copy();h.remove_edges_from(bridges)
        parts={v:i for i,c in enumerate(nx.connected_components(h)) for v in c}
        t=nx.Graph()
        for a,b in bridges:t.add_edge(parts[a],parts[b],length=float(np.linalg.norm(P[a]-P[b])))
        marked={parts[i] for i in range(n)};cut=0.
        for a,b in list(t.edges):
            w=t[a][b]['length'];t.remove_edge(a,b);side=nx.node_connected_component(t,a)
            if marked.intersection(side) and marked.difference(side):cut+=w
            t.add_edge(a,b,length=w)
        return cut/sum(float(np.linalg.norm(P[a]-P[b])) for a,b in E)
    for turn in range(3):
        before=P.copy()
        changed=False
        for i in sorted(g):
            if i<n or g.degree(i)<1:continue
            nb=sorted(g[i]);Q=P[nb];old=P[i].copy()
            oldlen=np.linalg.norm(Q-old,axis=1).sum()
            oldhits=[H[key(i,j)] for j in nb]
            for h in oldhits:count[h]-=1
            base=weights[count>0].sum()
            med=old.copy()
            for _ in range(12):
                d=np.maximum(np.linalg.norm(Q-med,axis=1),1e-5)
                med=np.sum(Q/d[:,None],axis=0)/np.sum(1/d)
            v=med-old
            # An off-axis move can exchange coverage between adjacent edges.
            bestlen=oldlen;bestp=None;besths=None
            if np.linalg.norm(v)>1e-5:
                for ang in (0.,-.26,.26,-.52,.52,-1.05,1.05):
                    c,sn=np.cos(ang),np.sin(ang)
                    dv=np.array([c*v[0]-sn*v[1],sn*v[0]+c*v[1]])
                    for frac in (1.,.65,.35,.15):
                        p=old+frac*dv
                        length=np.linalg.norm(Q-p,axis=1).sum()
                        if length>=bestlen-1e-5:continue
                        hs=[hits(p,q) for q in Q]
                        union=np.unique(np.concatenate(hs))
                        if base+weights[union[count[union]==0]].sum()+1e-8<required:continue
                        bestlen=length;bestp=p;besths=hs
            if bestp is not None:
                P[i]=bestp;changed=True
                for j,h in zip(nb,besths):H[key(i,j)]=h;count[h]+=1
            else:
                for h in oldhits:count[h]+=1
        if not changed:break
        # Keep the original topology's directness and resilience margins.
        if detour()>initial_detour+.003 or cut_share()>.0275:
            P[:]=before
            H={key(a,b):hits(P[a],P[b]) for a,b in E}
            count=np.zeros(len(xy),int)
            for h in H.values():count[h]+=1
            break
    return {'nodes':P.tolist(),'links':net['links'],'peaks':net['peaks']}

def steiner_refine(net,n,xy,weights,tree,coverage):
    """Split fixed peak junctions using shorter three-terminal Steiner trees."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import shortest_path
    P=[np.array(p,dtype=float) for p in net['nodes']]
    g=nx.Graph();g.add_edges_from(net['links'])
    def key(a,b):return tuple(sorted((a,b)))
    def hits(p,q):
        v=q-p;vv=float(v@v)
        ix=np.asarray(tree.query_ball_point((p+q)/2,np.sqrt(vv)/2+1.00001),int)
        t=np.clip(((xy[ix]-p)@v)/vv,0,1) if vv else np.zeros(len(ix))
        return ix[np.sum((xy[ix]-p-t[:,None]*v)**2,axis=1)<=.998**2]
    H={key(a,b):hits(P[a],P[b]) for a,b in g.edges()}
    count=np.zeros(len(xy),int)
    for h in H.values():count[h]+=1
    def valid():
        e=np.array(list(g.edges()),dtype=int)
        w=np.array([np.linalg.norm(P[a]-P[b]) for a,b in e])
        mat=coo_matrix((np.r_[w,w],(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(len(P),len(P))).tocsr()
        d=shortest_path(mat,directed=False,indices=np.arange(n))[:,:n]
        ij=np.triu_indices(n,1);eu=distance_matrix(np.array(P[:n]),np.array(P[:n]))
        if not np.isfinite(d[ij]).all() or np.mean(d[ij]/eu[ij])>max_detour:return False
        br=list(nx.bridges(g));h=g.copy();h.remove_edges_from(br)
        parts={v:i for i,c in enumerate(nx.connected_components(h)) for v in c}
        t=nx.Graph()
        for a,b in br:t.add_edge(parts[a],parts[b],weight=float(np.linalg.norm(P[a]-P[b])))
        marked={parts[i] for i in range(n)};cut=0.
        for a,b in list(t.edges):
            w0=t[a][b]['weight'];t.remove_edge(a,b);side=nx.node_connected_component(t,a)
            if marked.intersection(side) and marked.difference(side):cut+=w0
            t.add_edge(a,b,weight=w0)
        return cut/w.sum()<=.0275
    def mean_detour():
        e=np.array(list(g.edges()),dtype=int);w=np.array([np.linalg.norm(P[a]-P[b]) for a,b in e])
        mat=coo_matrix((np.r_[w,w],(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(len(P),len(P))).tocsr()
        d=shortest_path(mat,directed=False,indices=np.arange(n))[:,:n]
        ij=np.triu_indices(n,1);return np.mean(d[ij]/distance_matrix(np.array(P[:n]),np.array(P[:n]))[ij])
    max_detour=mean_detour()+.001
    for iteration in range(30):
        candidates=[]
        for i in range(n):
            for j in sorted(g[i]):
                for k in sorted(g[i]):
                    if k<=j or g.has_edge(j,k):continue
                    Q=np.array([P[i],P[j],P[k]]);s=Q.mean(axis=0)
                    for _ in range(35):
                        d=np.maximum(np.linalg.norm(Q-s,axis=1),1e-8)
                        s=(Q/d[:,None]).sum(axis=0)/(1/d).sum()
                    ds=np.linalg.norm(Q-s,axis=1)
                    if ds.min()<1e-4:continue
                    gain=np.linalg.norm(P[i]-P[j])+np.linalg.norm(P[i]-P[k])-ds.sum()
                    if gain>1e-4:candidates.append((-gain,i,j,k,s))
        changed=False
        for _,i,j,k,s in sorted(candidates,key=lambda a:a[:4]):
            old=[key(i,j),key(i,k)]
            if not all(e in H for e in old):continue
            hs=[hits(s,P[v]) for v in (i,j,k)]
            for e in old:count[H[e]]-=1
            union=np.unique(np.concatenate(hs))
            if weights[count>0].sum()+weights[union[count[union]==0]].sum()+1e-8<coverage*weights.sum():
                for e in old:count[H[e]]+=1
                continue
            m=len(P);P.append(s);g.remove_edges_from(old);g.add_edges_from([(m,i),(m,j),(m,k)])
            if not valid():
                g.remove_node(m);g.add_edges_from(old);P.pop()
                for e in old:count[H[e]]+=1
                continue
            for e in old:del H[e]
            for v,h in zip((i,j,k),hs):H[key(m,v)]=h;count[h]+=1
            changed=True
            break
        if not changed:break
    return {'nodes':[p.tolist() for p in P],'links':[list(e) for e in sorted(H)],'peaks':net['peaks']}

if __name__=='__main__':
    json.dump(design(json.load(open(sys.argv[1]))),open(sys.argv[2],'w'),separators=(',',':'))
