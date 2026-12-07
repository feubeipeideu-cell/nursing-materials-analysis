# 临床护理器材高分子材料降解分析系统 V1.0
四材料扩展登记候选版。主界面为本地网页，分析标准化轨迹而非生成动力学轨迹。
## Mac 安装、测试与运行
在解压后的新目录执行：
```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-test.txt
python -m unittest discover -v
python local_web.py
```
浏览器访问 http://127.0.0.1:8502/ 。停止使用 Ctrl+C。仅运行主界面可只安装 NumPy；完整测试需 RDKit。备用 Streamlit 界面需 requirements.txt 中其他依赖，未完成实机验证。
## 数据和限制
内置人工轨迹及 PU、PEU、PVC、PDMS 单帧参考构象均非真实动力学轨迹。JSON 输入需 symbols、times_ps、bond_orders；可选 backbone_bonds、coords_angstrom、cell_angstrom、storage_floor。主链标注须对应初始键。阈值大于0且小于2，并不得低于存储下限；确认帧数为1至100整数。未标注主链不得推定保留率。单帧不能推断动态变化。分子式不区分异构体。含碳连通组分质量不等同于实验分子量。仅科研辅助，不用于临床安全或更换决策。
## 新增材料
PVC：封端低聚物 C9H16Cl4，29 原子，4 个 C–Cl 初始连接。PDMS：封端低聚物 C10H30O3Si4，47 原子，6 个 Si–O 初始连接。两者均由 RDKit ETKDGv3 生成并经 UFF 优化收敛，非商业配方、非动力学轨迹。Cl 与 Si 已由质量表支持；专项分析按元素对追踪初始连接，不等同于脱氯产物鉴定或实际降解率。报告字段 ccl_series、sio_series、ccl_sites、sio_sites；无相应初始连接时比例为 null。PVC 的 C–C 主链与 PDMS 的 Si–O 骨架已显式标注。
## 验收
前版 Mac 实机基础功能通过（用户确认回归测试通过，终端记录待归档）。四材料扩展版 32 项自动化测试通过，含新增真实本地 HTTP 接口请求；隔离浏览器使用真实计算结果夹具完成专项展示和下载测试。扩展版仍需 Mac 复测，未验证真实 RKF 和临床性能。建议先使用 local_web.py；备用 Streamlit 界面未同步扩展且不作为本次登记主界面。详见 registration。
