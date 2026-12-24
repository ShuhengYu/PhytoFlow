"""Strict numeric projections shared by the format checker and the editable Studio views."""
import math
import numpy as np

VIEWS={"pan_scores","pan_distances","pan_intersections"}


def validate(name,header,rows):
    from .contracts import SCHEMA
    spec=SCHEMA[name]
    rows=list(rows)
    if (not 1<=len(rows)<=200 or not 3<=len(header)<=201 or len(set(header))!=len(header)
            or list(header[:len(spec["fields"])])!=spec["fields"]
            or any(not str(k).strip() for k in header) or any(len(row)!=len(header) for row in rows)):
        raise ValueError("Check dimensions and column names / 核对转图尺寸与表头")
    labels=[str(row[0]).strip() for row in rows]
    try:
        arr=np.asarray([row[1:] for row in rows],dtype=float)
    except (TypeError,ValueError) as exc:
        raise ValueError("Invalid value / 转图数值有误") from exc
    if not np.isfinite(arr).all():
        raise ValueError("Missing or non-finite value / 转图不接受缺测或非有限值")
    if name=="pan_intersections":
        weights=[float(x) for x in labels]
        if (not all(math.isfinite(x) and 1<=x<=150000 and x.is_integer() for x in weights)
                or sum(weights)>150000 or not np.isin(arr,[0,1]).all() or not arr.any(1).all()
                or len(set(map(tuple,arr)))!=len(arr)):
            raise ValueError("Require distinct nonempty binary patterns with positive counts / 组合须互斥、非空且频数为正整数")
        return list(map(int,weights)),arr.astype(bool)
    if len(set(labels))!=len(labels) or any(not x for x in labels):
        raise ValueError("Duplicate or empty material / 材料标识为空或重复")
    if name=="pan_scores":
        if len(labels)<3 or len(header)!=3 or not np.ptp(arr,axis=0).all():
            raise ValueError("Two varying score axes and ≥3 materials required / 至少三份材料且需要两条有差异的轴")
    elif (labels!=list(header[1:]) or not np.allclose(arr.T,arr,rtol=0,atol=1e-12)
          or not (np.diag(arr)==0).all() or arr.min()<0 or arr.max()>1):
        raise ValueError("Require a symmetric [0,1] matrix in matching order with diagonal zero / 需行列同序、零对角的对称距离矩阵")
    return labels,arr
