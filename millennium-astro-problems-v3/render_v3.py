"""Pure Markdown renderers for the versioned astronomy catalogue."""

from __future__ import annotations

from collections import Counter
import re
from catalog_io import tier, status, feasibility


ARXIV = re.compile(r"\b\d{4}\.\d{4,5}v[1-9]\d*\b")


def clean(value):
    return str(value).strip().replace("|", "\\|").replace("\r", " ").replace("\n", " ")


def score(problem):
    rubric = problem["investment_rubric"]
    total = sum(rubric[name] for name in ("math_depth", "public_data", "single_gpu",
                                                "falsifiability", "novelty_headroom"))
    if total != rubric["raw_score_25"]:
        raise ValueError(f"Score mismatch for {problem['problem_id']}")
    return total


def link_ref(reference):
    aid = reference["arxiv_id"]
    if not ARXIV.fullmatch(aid):
        raise ValueError(f"Unpinned arXiv reference {aid}")
    return f"[{aid}](https://arxiv.org/abs/{aid})"


def refs(problem, limit=None):
    items = problem["key_arxiv_refs"]
    if limit is not None:
        items = items[:limit]
    return "、".join(link_ref(item) for item in items) or "—"


def contract(problem):
    spec = problem.get("high_exec_spec")
    fields = ("deliverable", "public_data", "competitors", "failure_criterion")
    if not spec or any(not spec.get(key) for key in fields):
        raise ValueError(f"Incomplete delivery contract for {problem['problem_id']}")
    return spec


def _line(*cells):
    return "| " + " | ".join(clean(cell) for cell in cells) + " |"


def _source_link(source_id, sources):
    item = sources[source_id]
    return f"[{source_id}]({item['url']})"


def overview(master, sources, ranked, counts) -> str:
    """Render the catalogue from checked records and the builder's ranking."""
    problems = master["problems"]
    ids = {p["problem_id"] for p in problems}
    if len(ids) != len(problems):
        raise ValueError("Duplicate problem ID")
    if any(p["problem_id"] not in ids for p in ranked):
        raise ValueError("Ranked item outside master")
    by_tier = Counter(tier(p) for p in problems)
    by_status = Counter(status(p) for p in problems)
    by_feasibility = Counter(feasibility(p) for p in problems)
    as_of = master["as_of"]
    lines = [
        "# 2026 天体物理世界级未解难题目录 v3", "",
        f"> 资料截点　{as_of}  ",
        f"> 题目总数　{len(problems)}  ",
        "> 研究题目、解决声明与学术裁决分别记录。科研优先级是待检验的投资判断。", "",
        "[完整 20 列目录](./millennium_astrophysics_open_problems_2026_v3.csv) · "
        "[逐条修订回复](./逐条修订回复表_v2_to_v3.md) · "
        "[版本证据库](./evidence_unified_arxiv_v3.json) · "
        "[构建清单](./millennium_catalog_manifest_v3.json)", "",
        f"本版列出 {len(ranked)} 个有具体预研计划的新方向。首项为 **{ranked[0]['title_zh']}**，"
        f"建议先做的工作是{ranked[0]['high_exec_spec']['deliverable']}" if ranked else "暂无符合预研条件的新方向。", "",
        "[查看预研排序与停止条件](#priorities) · [查阅逐题证据](#topics)", "",
        "## 一、目录结构与证据口径", "",
        "| 类型 | 数量 |", "|---|---:|",
    ]
    for label, number in (
        ("Tier-M1 基础定律和数学物理", by_tier["Tier-M1"]),
        ("Tier-M2 新基础物理", by_tier["Tier-M2"]),
        ("Tier-M3 天体物理机制", by_tier["Tier-M3"]),
        ("完全开放", by_status["GENUINELY_OPEN"]),
        ("部分收窄", by_status["PARTIALLY_NARROWED_STILL_OPEN"]),
        ("有解决声明或重要争议待核", by_status["CONTESTED_2026"]),
        ("HIGH", by_feasibility["HIGH"]),
        ("MEDIUM", by_feasibility["MEDIUM"]),
        ("LOW", by_feasibility["LOW"]),
        ("证据库唯一 arXiv 记录", counts["library"]),
        ("CSV 核心引用的唯一 arXiv 论文", counts["core"]),
        ("CSV 全部字段涉及的唯一 arXiv 论文", counts["csv"]),
        ("非 arXiv 来源", len(sources)),
    ):
        lines.append(_line(label, number))
    lines.append(_line("本总览涉及的唯一 arXiv 论文", "__OVERVIEW_ARXIV_COUNT__"))
    lines += ["", "文献数说明覆盖范围，具体结论以样本、假设和核验状态为准。", ""]

    highlights = sorted((p for p in problems if p.get("highlight_order") is not None),
                        key=lambda p: (p["highlight_order"], p["problem_id"]))
    if highlights:
        lines += ["## 二、重点问题速查", "",
                  "下表链接到对应条目的进展、未解问题与证据范围。", "",
                  "| 题号 | 问题 | 解读限制 |", "|---|---|---|"]
        for row in highlights:
            pid = row["problem_id"]
            lines.append(_line(f"[{pid}](#topic-{pid})", row["title_zh"], row["zero_hype_caveat_zh"]))
        lines += [""]
    lines += ["## 三、全目录索引", "",
              "| 题号 | v1 源 | 评级 | 题目 | 状态 | 可攻关度 | 五维分 | 交叉依赖 | 代表论文 |",
              "|---|---|---|---|---|---|---:|---|---|"]
    for problem in problems:
        deps = ", ".join(problem["cross_dependencies"]) or "—"
        lines.append(_line(f"[{problem['problem_id']}](#topic-{problem['problem_id']})", f"`{problem['v1_source_id']}`",
                           tier(problem), problem["title_zh"], status(problem), feasibility(problem),
                           f"{score(problem)}/25", deps, refs(problem, 3)))
    lines += ["", '<a id="priorities"></a>', "", "## 四、候选方向排序", "",
              "排序只比较已有具体交付目标且未被标记为直接重叠的方向。HIGH 和 MEDIUM 都可进入数据预检。"
              "评分是编辑判断，未进行计算资源基准测试。每维 1–5 分，总分相同时先比较数学深度，再比较公开数据，最后按题号升序。", "",
              "| 名次 | 题号 | 方向 | 数学 | 数据 | 单卡 | 可证伪 | 创新空间 | 总分 | 当前建议 |",
              "|---:|---|---|---:|---:|---:|---:|---:|---:|---|"]
    for position, problem in enumerate(ranked, 1):
        pid = problem['problem_id']
        r = problem['investment_rubric']
        lines.append(_line(position, f"`{pid}`", f"[{problem['title_zh']}](#plan-{pid})",
                           r['math_depth'], r['public_data'], r['single_gpu'], r['falsifiability'],
                           r['novelty_headroom'], f"{score(problem)}/25", problem['priority_stage']))
    for problem in ranked:
        pid = problem["problem_id"]
        spec = contract(problem)
        lines += ["", f'<a id="plan-{pid}"></a>', "", f"### {pid}　{problem['title_zh']}", "",
                  problem["score_reason"], "", f"- **交付目标**　{spec['deliverable']}",
                  f"- **数据**　{spec['public_data']}", f"- **直接竞争**　{spec['competitors']}",
                  f"- **停止条件**　{spec['failure_criterion']}"]
    overlaps = [p for p in problems if p["overlaps_active_N1_N4"] and feasibility(p) == "HIGH"]
    if overlaps:
        lines += ["", "### 与团队现有轨道重叠的 HIGH 题目", "",
                  "| 题号 | 轨道 | 分数 | 交付目标 | 公开数据 | 直接竞争 | 失败判据 |",
                  "|---|---|---:|---|---|---|---|"]
        for problem in overlaps:
            spec = contract(problem)
            lines.append(_line(f"`{problem['problem_id']}`", problem.get("track", ""),
                               f"{score(problem)}/25", spec["deliverable"], spec["public_data"],
                               spec["competitors"], spec["failure_criterion"]))

    lines += ["", '<a id="topics"></a>', "", "## 五、逐题问题与证据边界", ""]
    for problem in problems:
        lines += [f'<a id="topic-{problem["problem_id"]}"></a>', "", f"### {problem['problem_id']}　{problem['title_zh']}", "",
                  f"**问题**　{problem['precise_statement_zh'].strip()}", "",
                  f"**研究意义**　{problem['why_millennium_grade_zh'].strip()}", "",
                  f"**新进展**　{problem['latest_2024_2026_progress_zh'].strip()}", "",
                  f"**核心瓶颈**　{problem['exact_unsolved_core_zh'].strip()}", "",
                  f"**证据边界**　{problem['zero_hype_caveat_zh'].strip()}", "",
                  f"**核心论文**　{refs(problem)}", ""]
        if problem.get("non_arxiv_refs"):
            lines += ["**其他一手资料**　" + "、".join(_source_link(key, sources)
                                                     for key in problem["non_arxiv_refs"]), ""]

    lines += ["## 六、非 arXiv 来源", "",
              "| 编号 | 原始资料 | 本版使用范围 |", "|---|---|---|"]
    for source_id, source in sources.items():
        lines.append(_line(f"`{source_id}`", f"[{source['title']}]({source['url']})",
                           source.get("scope", "见原文")))
    lines += ["", "## 七、复核入口", "",
              "[20 列完整目录](./millennium_astrophysics_open_problems_2026_v3.csv) · "
              "[二审修订回复](./逐条修订回复表_v2_to_v3.md) · "
              "[题目主记录](./problems_v3_master.json) · "
              "[文献记录](./evidence_unified_arxiv_v3.json)", ""]
    content = "\n".join(lines)
    overview_papers = {match.group().split("v", 1)[0] for match in ARXIV.finditer(content)}
    return content.replace("__OVERVIEW_ARXIV_COUNT__", str(len(overview_papers)))


def replies(master, notes, mapping, ranked) -> str:
    """Render every revision note and the supplied check results without self-certification."""
    problems = master["problems"]
    known = {p["problem_id"]: (n,p) for n,p in enumerate(problems,2)}
    rows = notes["responses"]
    lines = ["# 二审意见逐条修订回复表（v2 至 v3）", "",
             f"> 资料截点　{master['as_of']}  ",
             f"> 回应条目　{len(rows)}  ",
             f"> v1 至 v3 的映射记录共 {len(mapping['mappings'])} 条，含拆分与新增项", "",
             "改写和证据复核分别记载。历史证明声明及数值结论以原始来源和独立复验为准。", "",
             "## 一、逐条修订", "",
             "| 编号或题号 | 原记录位置与原表述（摘记） | 判定及理由 | 依据与版本 | 新表述及位置 | 核验结果与未决项 |",
             "|---|---|---|---|---|---|"]
    for row in rows:
        ids = row["ids"]
        if any(identifier not in known for identifier in ids):
            raise ValueError(f"Unknown problem in revision {row['item']}")
        if not row.get("change") or not row.get("limit"):
            raise ValueError(f"Incomplete revision {row['item']}")
        where = [row["locator"]] if row["locator"] else []
        evidence = [row["basis"]] if row["basis"] else []
        for pid in ids:
            number, problem = known[pid]
            where.append(f"[{pid}](./天体物理世界级未解难题简明总览_v3_20261231.md#topic-{pid})（CSV 第 {number} 行）")
            evidence.extend(link_ref(ref) for ref in problem["key_arxiv_refs"]
                            if ref["role"] != "延伸阅读或竞争研究")
            evidence.extend(problem["non_arxiv_refs"])
        if not all((row["original"], row["decision"], where, evidence)):
            raise ValueError(f"Incomplete reply trace {row['item']}")
        lines.append(_line(row["item"], row["original"], row["decision"],
                           "、".join(dict.fromkeys(evidence)), "、".join(where)+"。"+row["change"],
                           "文稿已核订。"+row["limit"]))

    lines += ["", "## 二、九项验收检查", "",
              "| 检查项 | 实测结果及未决事项 |", "|---|---|"]
    for check in notes["checks"]:
        if not check.get("item") or not check.get("detail"):
            raise ValueError("Incomplete acceptance check")
        lines.append(_line(check["item"], check["detail"]))

    lines += ["", "## 三、新旧题号追溯", "",
              "| v1 题号 | v2 题号 | v3 题号 | 调整 |", "|---|---|---|---|"]
    for item in mapping["mappings"]:
        lines.append(_line(item["v1_id"], item["v2_id"], item["v3_id"], item["action"]))

    lines += ["", "## 四、补充说明", ""]
    for item in notes["supplement"]:
        identifier = item["id"]
        if identifier not in known:
            raise ValueError(f"Unknown supplement ID {identifier}")
        lines += [f"### {identifier}", "", item["text"].strip(), ""]
    lines += ["## 五、当前候选顺序", "",
              "此表从当前主记录的五维评分、交付契约和在研重叠状态计算。",
              "", "| 排名 | 题号 | 分数 | 阶段 |", "|---:|---|---:|---|"]
    for position, problem in enumerate(ranked, 1):
        lines.append(_line(position, problem["problem_id"], f"{score(problem)}/25",
                           problem.get("priority_stage", "")))
    lines += ["", "[返回中文总览](./天体物理世界级未解难题简明总览_v3_20261231.md)", ""]
    return "\n".join(lines)
