"""Strict fixed-atom RKF adapter; actual AMS files require integration validation."""
import argparse,json
import numpy as np
from core import analyze

def decode_bonds(index,atoms,orders,n):
    ix=np.atleast_1d(index); at=np.atleast_1d(atoms); v=np.atleast_1d(orders).astype(float)
    if not np.all(ix==ix.astype(int)) or not np.all(at==at.astype(int)): raise ValueError('非整数索引')
    ix=ix.astype(int)-1; at=at.astype(int)-1
    if len(ix)!=n+1 or ix[0]!=0 or ix[-1]!=len(at) or len(at)!=len(v) or np.any(np.diff(ix)<0) or np.any(at<0) or np.any(at>=n) or not np.isfinite(v).all() or np.any(v<0): raise ValueError('RKF 键级数组不合法')
    b=np.zeros((n,n)); seen={}
    for i in range(n):
        for j,k in zip(at[ix[i]:ix[i+1]],range(ix[i],ix[i+1])):
            if i==j: raise ValueError('不支持周期自连接')
            p=tuple(sorted((i,int(j))))
            if p in seen and not np.isclose(seen[p],v[k]): raise ValueError('重复键级不一致')
            seen[p]=v[k]; b[i,j]=b[j,i]=v[k]
    return b

def convert(reader,times_ps, symbols, *, source, storage_floor):
    """Explicit times and atom ordering from verified source; never fall back to static bonds."""
    n=len(symbols); m=int(reader.read('History','nEntries'))
    if len(times_ps)!=m: raise ValueError('时间表必须逐帧匹配 History')
    if not 0<=storage_floor<1: raise ValueError('需确认原始键级输出下限')
    if m*n*n>10_000_000: raise ValueError('密集矩阵过大，请使用较小的轨迹区间')
    b=[]; c=[]
    for k in range(1,m+1):
        # Reject changing-system history rather than guessing atom identity.
        if ('History',f'SystemVersion({k})') in reader: raise ValueError('暂不支持 SystemVersion 轨迹')
        fields=[reader.read('History',f'Bonds.{x}({k})') for x in ('Index','Atoms','Orders')]
        if ('History',f'Bonds.CellShifts({k})') in reader and np.any(reader.read('History',f'Bonds.CellShifts({k})')): raise ValueError('暂不支持跨周期键')
        b.append(decode_bonds(*fields,n).tolist())
        xyz=np.asarray(reader.read('History',f'Coords({k})'),float).reshape(n,3)*0.529177210903
        if not np.isfinite(xyz).all(): raise ValueError('坐标无效')
        c.append(xyz.tolist())
    d=dict(symbols=symbols,times_ps=times_ps,bond_orders=b,coords_angstrom=c,source=source,synthetic=None,storage_floor=storage_floor,material='用户声明：聚氨酯',provenance='RKF 导入，尚未独立验证')
    analyze(d,max(.3,storage_floor)); return d

def main():
    p=argparse.ArgumentParser(); p.add_argument('rkf'); p.add_argument('metadata'); p.add_argument('output'); a=p.parse_args()
    from scm.plams import KFFile
    with open(a.metadata) as f: meta=json.load(f)
    d=convert(KFFile(a.rkf),meta['times_ps'],meta['symbols'],source=a.rkf,storage_floor=meta['storage_floor'])
    for key in ('backbone_bonds','condition','temperature_K','cell_angstrom'):
        if key in meta: d[key]=meta[key]
    with open(a.output,'w') as f: json.dump(d,f,ensure_ascii=False,allow_nan=False)
if __name__=='__main__': main()
