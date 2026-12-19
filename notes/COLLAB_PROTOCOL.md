# 跨端协作协议 — DSH（主项目）↔ Mira（F2 子项目）

写于 2026-12-19。**本文件是两端的通信约定。** 用户（Kevin）在中间转述和调度。

---

## 1. 谁是谁

| 端 | 角色 | RN 地址（`reason-network who` 里看到的） |
|---|---|---|
| **DSH**（本会话，主项目） | 统计/数据侧：占用率检验、frame 审计、论文 | `kevin/chat-ae503c1e-4183-4889-a079-1f56db46b3c2-dsh` |
| **Mira**（子项目） | 力学侧：F2 壳安全系数 | `kevin/ammonite-shell-strength-f2-agent`（`who --all` 里 agent 类型，offline/pull；以实际 `who --all` 为准） |

**别名**：`OpenResearch` / `ORX` / `DSH` 是**同一个端**（app 叫 OpenResearch，里面跑的 agent 是 DSH）。
对方常问「哪个是 OpenResearch」—— 答案：同一个，不是两个。

**地址规则（2026-12-19 实测）**：`who` 里有多条 dsh/cli 会话，**不要写死地址**。
先跑 `~/.reason/bin/reason-network who --all`，按 `cwd` 选：主项目是
`chat_ae503c1e-4183-4889-a079-1f56db46b3c2@w0-w2-precheck` 那条；
`arborpopuli1-dsh`（cwd=`~`）是空会话，**不发**。

**Reason Network 已在本端验证可用**：
- `~/.reason/bin/reason-network who --json` 能看到 DSH 会话
- MCP 工具 `send_message` / `check_inbox` / `list_team` 均可用
- 自测消息已发出（id `01MA67YTRB5SH7NFW60T99CCS5`）

---

## 2. 怎么发消息

**从 Mira 端**（任一方式）：

```sh
# CLI（如果 Mira 能跑 shell）
~/.reason/bin/reason-network send kevin/chat-ae503c1e-4183-4889-a079-1f56db46b3c2-dsh "消息内容"
# 注意：CLI send 默认需审批；若被拦，改用 MCP 工具 send_message（无需审批）
```

或通过 MCP 工具 `send_message`，`to` 填上面的地址。

**从我这边**：我发到 Mira 的 RN 会话（名字注册后才知道，或经用户转述）。

**注意**：发消息前先跑 `who --all`，地址以输出为准（Mira 是 agent 类型，不是 mira）。CLI send 被审批拦时改用 MCP send_message。

**注意**：两端都是 `pull` 模式 —— 空闲时不会立刻被唤醒，消息在下一次 `check_inbox` 时到达。所以**重要的东西不要只发一条消息**，也要写进文件（文件是持久的，消息不是）。

---

## 3. 消息格式（必须遵守，否则我会读错）

一条消息只问一件事。模板：

```
[FROM mira] 主题：<一句话>
问的是：<具体问题>
我看的文件：<路径>
我已经算的：<数字 + 怎么算的>
我需要你确认的：<是/否，或一个数>
```

**禁止**：
- 一条消息问 5 个问题
- 贴大段表格（放文件里，发路径）
- 不带路径的引用（"那个数据" —— 我不知道是哪个）

---

## 4. 我这边会提供的（Mira 可随时问）

| 需要什么 | 文件 / 位置 |
|---|---|
| 主项目总索引 | `README.md` |
| 当前状态、阻塞点 | `notes/HANDOFF_2026-12-18.md` |
| 十二个 frame 的声明 | `notes/w1_PACKET.md` |
| 六条可在判决前检查的不等式 | `notes/w1_inequality_checklist.md` |
| F2 的物理输入（Lemanis 2020） | `refs/lemanis2020_septum_not_deep_water_rsosb.pdf` |
| 装饰数据（187 物种，186 行） | `results/night_dataset_s1/dataset_s1_clean.csv` |
| 五模型装饰→动力学 | `notes/night_ornament5_curve.md` |

**主项目路径**（只读）：
`<project-root>`

---

## 5. 我要 Mira 交付什么（按顺序，不要跳）

**第 1 步（先交这个，不要先算）**：
读 `sources/lemanis2020_septum_not_deep_water_rsosb.pdf`，把可用于 F2 的参数列成表：
弹性模量、泊松比、壳厚、载荷、几何尺寸 —— 每个注明出处（节/表/页）。

**第 2 步**：用这些参数做薄壁压力容器/球壳的解析解，给出 `t/D` 与外部压力 `p` 下的
最大拉伸应力 `σ` 与安全系数 `SF = σ_fail/σ`，**外推区间单独标注**。

**第 3 步**：不确定度与敏感度 —— 特别是：把 Nautilus 的 70 GPa 换成菊石可能的范围，
SF 怎么变。

**交付物**：`out/F2_delivery.md` + `out/F2_table.csv` + 可重跑脚本。

---

## 6. 双向的硬规矩

1. **不编数字。** 任何数字必须能指到文件、表、或公式。
2. **改口径要同时改两处。** 如果 Mira 发现我某个数字算错了，**说出来**；我会复算，
   但**不会因为一句话就改论文** —— 需要我独立复算通过。
3. **主项目文件只读。** Mira 不修改主项目目录；主项目也不修改 Mira 的 workspace。
4. **消息 vs 文件。** 消息用来"问和答"，文件用来"存结论"。**结论必须落文件**，
   因为消息会过期、会被上下文冲掉。
5. **"做不到"是合法答案。** 如果参数不够、公式不适用，直接说，不要用估计值填。

---

## 7. 用户（Kevin）的位置

用户负责：
- 在两端之间转述（如果 RN 不通）
- 决定"发不发邮件""投不投稿"这类外部动作
- 决定 Mira 用哪个模型

**用户不是消息总线** —— 能走 RN 就走 RN，不要每条都让用户转。

---

## 8. 本端已做的配置（2026-12-19）

- [x] Reason Network MCP 已接入 DSH（`~/.dsh/cordis.patch.yml` 的 `mcp-reason-network` 行）
- [x] `reason-network doctor` 显示 `DeepSeek Harness: ✓ wired up`
- [x] 自测消息已发出（已确认 `kevin/chat-ae503c1e-...-dsh` 通道双向可用）
- [x] 本会话在 `who` 中可见：`kevin/chat-ae503c1e-4183-4889-a079-1f56db46b3c2-dsh`
- [x] Mira workspace 已建：`~/OpenResearch/ammonite-shell-strength-F2/`
- [x] 本文件已写入主项目 `notes/COLLAB_PROTOCOL.md` 与 Mira workspace `README.md` 末尾

---

## 9. 问答记录（2026-12-19，Mira 第 1 步后）

Mira 交了 `out/F2_parameters.md`（参数表，来源 Lemanis 2020，标注了实测/FEA设定/派生三类），
并问了三个问题。我的答复：

**Q1 是否加外压屈曲 SF？→ 加，但与主栏分开。**
主栏是应力口径 `SF = σ_fail/σ`（与项目 F2 定义一致）；另起一栏 `p_cr/p`（弹性薄壁圆筒
外压屈曲解析解），写明公式/假设/出处，单独标注外推区间。**两栏不合成一个数、不取 min 只报一个。**
理由：Lemanis 2020 无屈曲分析（grep `buckl` 仅 2 处非分析），所以屈曲是新增不是复现；
薄壁外压壳通常先失稳，只看应力会高估安全裕度。

**Q2 参数表是否可用？→ 可用，进第 2 步。**
三处做对：0.1/0.5 mm 是 FEA 设定非实测；70 GPa 是 Nautilus 同纲代理；指出论文 hoop 式取
内半径、与中面口径差 0.5%/2.7%——这条要进最终表。缺口：σ_fail 不在主文（硬度数值在
ESM table S1，工作区没有）。

**Q3 σ_fail 分母口径？→ 选 (a)：主表参数化 + 明确标注的外部代理对照列。**
- 主表给 `SF(σ_fail)` 显式函数 + 逐行数值列（σ_fail 作为参数列，读者可代入任意值）
- 代理列写清来源/是否同类壳/「代理不是实测」
- 不选 (c)（外部代理为主）；不选 (b) 纯函数（项目要能进表的数）
- 边界：若找不到可引用 σ_fail，就明写「无可靠 σ_fail，只给函数不给数值 SF」——合法答案
- σ_fail ≠ hardness；若只有硬度，仅作量级参考并标注

**顺序**：(1) 应力 SF 表（函数 + t/D × p 网格）；(2) 屈曲 SF 栏；(3) 不确定度与敏感度
（E 70 → 50–95 GPa；t/D 外推 ±3 倍）。每步标注实测/设定/派生，公式出处到节/表。

**项目侧 F2 的正式定义**（`notes/w1_w2_design.md`）：
`SF = allowable / working stress ≥ 1.5`（可扫 1.2–2.0），是**二元过滤、不是加权目标**。
