"""Validation and reproducible report for the nursing materials research tool."""
import hashlib
import json
import math
import numpy as np
from core import analyze
from pu import graph_metrics, rdf
from specialty import track
from peu_analysis import track_ethers
from materials import track_initial_pairs

def report(data, cutoff=.3, confirm=2):
    if not isinstance(data, dict):
        raise ValueError('输入必须为 JSON 对象')
    if not isinstance(data.get('symbols'), list) or not all(isinstance(s,str) for s in data['symbols']):
        raise ValueError('元素列表无效')
    n=len(data['symbols']); m=len(data['times_ps'])
    if n*n*m>10_000_000:
        raise ValueError('轨迹过大，请分段处理')
    floor=float(data.get('storage_floor',0))
    if not math.isfinite(cutoff) or not 0<cutoff<2:
        raise ValueError('键级阈值必须大于0且小于2')
    if type(confirm) is not int or not 1<=confirm<=100:
        raise ValueError('连续确认帧数必须为1至100的整数')
    if not math.isfinite(floor) or not 0<=floor<2 or cutoff<floor:
        raise ValueError('分析阈值与原始键级输出下限不相容')
    b=np.asarray(data['bond_orders'],float)
    if b.ndim!=3 or np.any(np.diagonal(b,axis1=1,axis2=2)!=0):
        raise ValueError('不支持自连接或错误矩阵')
    if 'coords_angstrom' in data:
        c=np.asarray(data['coords_angstrom'],float)
        if c.shape!=(m,n,3) or not np.isfinite(c).all():
            raise ValueError('坐标维度或数值无效')
    rows,events=graph_metrics(data,cutoff,confirm)
    motif_rows,tagged,motifs=track(data,cutoff,confirm)
    _,raw,species=analyze(data,cutoff)
    result=dict(version='V1.0',data_status='合成/参考数据' if data.get('synthetic') is True else '用户导入，未独立验证',material=data.get('material','未声明'),condition=data.get('condition','未声明'),input_sha256=hashlib.sha256(json.dumps(data,sort_keys=True,ensure_ascii=False,allow_nan=False).encode()).hexdigest(),cutoff=cutoff,confirmation_frames=confirm,summary=rows,confirmed_events=tagged,raw_events=raw,species=species,motifs=motifs,motif_series=motif_rows,warnings=['仅供科研辅助，不用于患者安全性或导管更换决策。','连通组分质量不等同于实验聚合物分子量。'])
    result['ether_series'],result['ether_sites']=track_ethers(data,cutoff)
    result['ccl_series'],result['ccl_sites']=track_initial_pairs(data,cutoff,('C','Cl'))
    result['sio_series'],result['sio_sites']=track_initial_pairs(data,cutoff,('Si','O'))
    if m == 1:
        result['warnings'].append('单帧参考结构：无法判断动态变化或持续事件。')
    elif m <= confirm:
        result['warnings'].append('可用变化帧不足以确认持续事件。')
    if not data.get('backbone_bonds'):
        result['warnings'].append('未提供主链拓扑标注，主链保留率不适用。')
    if 'cell_angstrom' in data and 'coords_angstrom' in data:
        if 'C' in data['symbols'] and 'O' in data['symbols']:
            result['rdf']=rdf(data,rmax=min(5.,min(data['cell_angstrom'])/2))
        else:
            result['warnings'].append('当前默认 C–O RDF 不适用于缺少对应元素的体系。')
    return result
