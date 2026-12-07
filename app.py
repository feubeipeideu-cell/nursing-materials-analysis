import json
import streamlit as st
import pandas as pd
from core import analyze,demo
from pu import graph_metrics,rdf,pu_model
from specialty import track
from pathlib import Path
st.set_page_config(page_title='临床护理器材材料降解分析',layout='wide')
st.title('临床护理器材高分子材料降解分析系统 V1.0')
st.caption('第三阶段开发原型｜聚氨酯静脉导管｜仅科研辅助')
st.sidebar.markdown('**护理器材材料参考库**')
material=st.sidebar.selectbox('研究对象',['聚氨酯静脉导管','聚氨酯引流器材（待验证）','聚氨酯泡沫敷料（待验证）'])
st.sidebar.caption('材料信息为研究分类，不代表具体商品配方。')
st.sidebar.download_button('下载 RKF 转换元数据模板',Path(__file__).with_name('rkf_metadata_example.json').read_bytes(),'rkf_metadata_example.json')
cut=st.sidebar.slider('键级阈值',0.1,0.9,0.3,0.05)
confirm=st.sidebar.slider('连续确认帧数',1,10,2)
mode=st.sidebar.radio('数据来源',['人工轨迹演示','聚氨酯参考构象','导入轨迹'])
files=st.file_uploader('轨迹 JSON（可多选）',type='json',accept_multiple_files=True) if mode=='导入轨迹' else []
items=[]
if mode=='人工轨迹演示': items=[('合成连接图',demo())]
if mode=='聚氨酯参考构象':
    _,d=pu_model(st.sidebar.slider('参考低聚物重复单元',1,5,3)); items=[('HDI/EG 参考构象',d)]
    st.download_button('导出参考拓扑 JSON',json.dumps(d),'pu_reference.json')
for i,f in enumerate(files):
    try: items.append((f'{i+1}. {f.name}',json.load(f)))
    except (ValueError,TypeError) as e: st.error(f'{f.name}: {e}')
series={}
for name,data in items:
    try:
        motif_rows,events,motifs=track(data,cut,confirm); rows,_=graph_metrics(data,cut,confirm); _,raw,species=analyze(data,cut)
        st.subheader(name)
        st.caption('研究分类：'+material+'；数据材料：'+str(data.get('material','未声明'))+'；条件：'+str(data.get('condition','未声明')))
        st.write('初始氨基甲酸酯候选结构追踪')
        st.dataframe(pd.DataFrame(motifs))
        if motifs: st.line_chart(pd.DataFrame(motif_rows).set_index('time_ps')['connected_fraction'])
        else: st.info('未识别到候选结构；不代表材料不含氨基甲酸酯。')
        st.download_button('导出特征键统计',pd.DataFrame(motif_rows).to_csv(index=False).encode('utf-8-sig'),'urethane.csv',key=name+'urethane')
        if data.get('synthetic') is not False: st.warning('合成/参考或来源未经确认的数据；不可当作真实模拟结果。')
        df=pd.DataFrame(rows); series[name]=df.set_index('time_ps')['initial_bond_retention']
        st.line_chart(df.set_index('time_ps')[['initial_bond_retention','backbone_retention']]); st.line_chart(df.set_index('time_ps')[['carbon_component_Mn_u','carbon_component_Mw_u']]); st.dataframe(df)
        for title,records in [('持续确认事件',events),('原始阈值跨越',raw),('分子式统计',species)]:
            st.write(title); table=pd.DataFrame(records); st.dataframe(table); st.download_button('导出 '+title,table.to_csv(index=False).encode('utf-8-sig'),title+'.csv',key=name+title)
        report=dict(research_category=material,condition=data.get('condition'),provenance=data.get('provenance'),motifs=motifs,motif_series=motif_rows,cutoff=cut,confirmation_frames=confirm,source=name,synthetic=data.get('synthetic'),summary=rows,confirmed_events=events,raw_events=raw,species=species)
        if 'coords_angstrom' in data and 'cell_angstrom' in data:
            try:
                rd=rdf(data); st.write('C–O RDF'); st.line_chart(pd.DataFrame(rd).set_index('r_angstrom')); report['rdf']=rd
            except ValueError as e: st.warning(str(e))
        st.download_button('综合 JSON 报告',json.dumps(report,ensure_ascii=False,indent=2),'analysis.json',key=name+'report')
    except (ValueError,KeyError,TypeError,IndexError,OverflowError) as e: st.error(f'{name}: {e}')
if len(series)>1: st.subheader('初始键保留比例对比（模型及条件须可比）'); st.line_chart(pd.DataFrame(series))
st.info('持续事件为连续帧阈值判定，不证明化学反应。含碳连通组分质量分布不等同于实验聚合物分子量。参考构象不是导管配方或分子动力学结果。')
