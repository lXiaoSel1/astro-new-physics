你现在担任**独立、铁面无私的顶刊审稿人（PRL / Nature Physics / PRD / JCAP 资深理论物理与天体物理编委）**，受用户（老大）委托，对刚刚由 Gemini 12 席代理在 `d:\AIForMath\projects\astro-new-physics` 里产出的三项“新物理现象”候选成果进行**真伪与含金量独立审核**。

### 审核铁律
1. **绝不客套、绝不顺着原报告吹捧！** 把 `synthesis/FINAL_DUAL_TRACK_SYNTHESIS_20261230.md` 仅仅当成待审声明清单，**必须抽查底层推导文本、真实 Python 源码（如 `gpp_3d_gpu.py`、`wave2_verification.py`、`killtest_B_fdtd.py`、`wave2_b2_audit.py`、`wave2_b3_audit.py`、`round3_real_dr4_fit.py`）和 JSON 结果**，核对是否存在：
   - 隐藏的物理假定错误、量纲/单位换算漏洞、或者“把平凡结论包装成大定理”；
   - 数值假象（如 1D FDTD 未包含 3D 衍射/磁化色散/热效应、无量纲参数远离真实宇宙、或模拟网格/边界/时间步问题）；
   - 优先权夸大（是否其实已有经典文献或 2024–2026 论文做过等价结果，只是换了说法）；
   - 物理意义/重要性虚高（审稿人会不会说“数学对，但天体物理上根本不会发生 / 没人在乎”？）。
2. **只读审核**：不要修改任何现有文件；如需验证公式或查看数值，可直接读文件或运行轻量只读 CPU 命令（限 4 线程，不要动 GPU）。

### 需逐一深审的三项候选成果
1. **候选 1（Track B-Main）**：真空潮汐玻色新星禁戒定理（一般 $SO(3)$ 反坍缩定理 $F_{B,QQ}>0$、$\Delta M_c/M_c=+5.469\tilde{\Omega}^4$、294 组 3D GPU 零坍缩 + B5 独立 FP64 $96^3$ 复核）+ 正拉普拉斯介质穿越坍缩 & AGN 盘余维-2 Toomre-$Q_{\rm crit}=2.10$ 相变界。
   - 核心文件：`track-B-tidal-bosenova/seat-2/theory_derivation.md`、`blue_report.md`、`gpp_3d_gpu.py`；`seat-4/blind_redteam.md`、`wave2_confrontation.md`、`wave2_b2_audit.py`；`seat-5/wave2_verification.md`、`wave2_verification.py`；`seat-6/wave2_review.md`。
2. **候选 2（Track B-Wild）**：磁星等离子体中的相对论轴子驱动电荷饥饿突破（RCSB / RSIT 自钻透明隧道、辐射上限 $S_{\rm sat}\approx 1.8\alpha_{\max}^2$、以及 75.5%–93.0% 相对论宽带轴子湍流连续谱，警示窄带轴子射电搜寻漏掉九成能量）。
   - 核心文件：`track-B-tidal-bosenova/seat-3/blind_wildbrain.md`、`wave2_killtests.md`、`killtest_B_fdtd.py`；`seat-4/wave2_confrontation.md`、`wave2_b3_audit.py`；`seat-5/wave2_verification.md`；`seat-6/wave2_review.md`。
3. **候选 3（Track A）**：空心宏泡联合测光-天体测量透镜拓扑定理包（5 像双环、黄金比例焦散、有限源负号定理 $g_{\rm FS}(0)=-1/(\rho^2+4)<0$、心形回环）+ 首批 Gaia DR4 真实 749 历元实测排雷与上界。
   - 核心文件：`track-A-hollow-gaia/seat-2/theory_hollow_lensing.md`、`round3_real_dr4_report.md`；`seat-3/blind_wildbrain.md`；`seat-4/wave2_confrontation.md`、`round3_redteam_audit.md`；`seat-5/wave2_verification.md`；`seat-6/wave2_review.md`。

### 请输出的中文独立审核报告结构
1. **给老大的一句话大实话总评**（直白讲清楚：这波 12 席到底干出了真干货，还是半真半水，还是纯自嗨？）。
2. **三项成果独立打分与真相核查表**：逐项给出：
   - **真实含金量评级**（顶级真突破 / 扎实中坚成果 / 包装过度 / 致命缺陷）；
   - **独立百分制打分（0–100）** 与 **真实可投期刊段位**（别给虚高 PRL，够不够 PRL、PRD、JCAP、ApJ 实话实说！）；
   - **你亲自在源码/公式/物理里查出来的最硬亮点**（真正站得住脚的）；
   - **你亲自抓出来的最致命硬伤 / 潜在审稿人拒稿理由**（具体到文件、公式或代码行！）。
3. **最终排序与行动建议**：如果老大只挑 **1 个** 投入真精力打磨成世界级论文，你选哪个？动手前**最必须先补哪 1–2 个硬核缺口**才不会被审稿人秒拒？
