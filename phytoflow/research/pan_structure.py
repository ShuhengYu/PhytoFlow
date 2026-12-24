"""Material ordinations, distance trees and exclusive sets. No imputation."""
from collections import Counter
import re
import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import pdist, squareform
from .tables import check


def decompose(gram, kind):
    eigen,basis=np.linalg.eigh((gram+gram.T)*.5)
    order=np.argsort(-eigen,kind="stable")
    eigen,basis=eigen[order],basis[:,order]
    tolerance=max(1.,float(np.abs(eigen).max()))*len(eigen)*np.finfo(float).eps*10
    eigen[np.abs(eigen)<=tolerance]=0.
    positive=eigen>0
    total=eigen[positive].sum()
    # Deterministic signs except in degenerate eigenspaces.
    axes=basis[:,positive]*np.sqrt(eigen[positive])
    for i,column in enumerate(axes.T):
        if column[np.argmax(np.abs(column))]<0:
            axes[:,i]*=-1
    rows=[dict(method=kind,axis=i+1,eigenvalue=float(value),
               fraction=float(value/total) if value>0 else None) for i,value in enumerate(eigen)]
    return axes,rows


def agglomerate(distance,method):
    n=len(distance)
    if method=="upgma":
        heights=[0.]*n
        for a,b,d,_ in linkage(squareform(distance,checks=False),method="average"):
            a,b=int(a),int(b)
            yield [a,b,float(d/2-heights[a]),float(d/2-heights[b])]
            heights.append(d/2)
        return
    # Neighbor joining. Retain negative branch estimates, including in Newick.
    dist=distance.copy()
    ids=list(range(n))
    while len(ids)>2:
        m=len(ids)
        total=dist.sum(1)
        q=(m-2)*dist-total[:,None]-total[None,:]
        i,j=np.triu_indices(m,1)
        which=np.argmin(q[i,j])
        a,b=i[which],j[which]
        d=dist[a,b]
        limb=(d+(total[a]-total[b])/(m-2))*.5
        yield [ids[a],ids[b],float(limb),float(d-limb)]
        keep=[k for k in range(m) if k not in (a,b)]
        updated=(dist[a,keep]+dist[b,keep]-d)*.5
        dist=np.pad(dist[np.ix_(keep,keep)],((0,1),(0,1)))
        dist[-1,:-1]=dist[:-1,-1]=updated
        ids=[ids[k] for k in keep]+[2*n-m]
    yield [*ids,float(dist[0,1]/2),float(dist[0,1]/2)]


def tree_result(distance,method,names):
    def quote(s):
        return s if re.fullmatch(r"[A-Za-z0-9_.-]+",s) else "'"+s.replace("'","''")+"'"
    nodes=[quote(s) for s in names]
    order=[[i] for i in range(len(names))]
    merges=list(agglomerate(distance,method))
    for a,b,l,r in merges:
        nodes.append(f"({nodes[a]}:{l:.15g},{nodes[b]}:{r:.15g})")
        order.append(order[a]+order[b])
    return dict(method=method,merges=merges,newick=nodes[-1]+";",order=order[-1],
                negative=sum(d<-1e-12 for m in merges for d in m[2:]))


def exclusive_sets(binary,names,top,report):
    patterns=Counter(map(bytes,np.packbits(binary,axis=1)))
    def items():
        for rank,(p,count) in enumerate(sorted(patterns.items(),key=lambda v:(-v[1],v[0])),1):
            mask="".join(f"{v:08b}" for v in p)[:len(names)]
            yield [rank,count,mask.count("1"),mask]
    report.write("intersections.tsv",["rank","groups","degree","pattern_in_distance_order"],items())
    from itertools import islice
    selected=list(islice(items(),top))
    return dict(patterns=len(patterns),top=selected,remaining=len(binary)-sum(row[1] for row in selected))


def structure(matrix,binary,names,options,report):
    data=np.asarray(matrix,dtype=np.float64).T
    presence=binary.T.astype(np.float64)
    check(np.count_nonzero(~presence.any(1))<2,
          "Distance between empty materials is undefined / 存在两份以上全空材料，距离无定义，请调整筛选")
    if options.distance=="jaccard":
        overlap=presence@presence.T
        size=np.diag(overlap)
        union=size[:,None]+size[None,:]-overlap
        np.fill_diagonal(union,1)
        dist=1-overlap/union
        np.fill_diagonal(dist,0.)
    else:
        dist=squareform(pdist(data,metric="braycurtis"))
    check(np.isfinite(dist).all(),"Non-finite distance / 距离不可计算")
    double=dist**2
    double-=double.mean(0,keepdims=True)
    double-=double.mean(1,keepdims=True)
    pcoa,eigen=decompose(-double/2,"PCoA")
    centered=data-data.mean(0)
    pca,pc_eigen=decompose(centered@centered.T,"PCA")
    for r in pc_eigen:
        r["eigenvalue"]/=(len(names)-1)
    rows=[]
    for i,s in enumerate(names):
        def two(scores):
            return [float(scores[i,k]) if k<scores.shape[1] else None for k in (0,1)]
        rows.append([s,*two(pca),*two(pcoa)])
    report.write("distance.tsv",["material",*names],([s,*row] for s,row in zip(names,dist.tolist())))
    report.write("ordination.tsv",["material","PC1","PC2","PCo1","PCo2"],
                 (["NA" if x is None else x for x in r] for r in rows))
    report.write("eigenvalues.tsv",["method","axis","eigenvalue","positive_fraction"],
                 (["NA" if x is None else x for x in r.values()] for r in [*pc_eigen,*eigen]))
    tree=tree_result(dist,options.tree,names)
    report.text_file("tree.nwk",tree["newick"]+"\n")
    return dict(distance=options.distance,matrix=dist.tolist(),names=names,ordination=rows,
                pca=pc_eigen,pcoa=eigen,negative_axes=sum(r["eigenvalue"]<0 for r in eigen),
                tree=tree,sets=exclusive_sets(binary,names,options.top,report),
                method="Ingroup materials, complete detected groups. PCA centers unscaled columns of the declared matrix. "
                "Jaccard uses presence, Bray–Curtis uses measured counts. PCoA double-centers squared distances. "
                "Scores use positive axes only. Negative eigenvalues are retained. Fractions use positive inertia. "
                "UPGMA uses average linkage. NJ midpoint display is unrooted. This is a content tree. "
                "Exclusive intersections use bit positions in the original distance.tsv header order.")
