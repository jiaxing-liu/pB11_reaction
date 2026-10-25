#!/usr/bin/env python3
"""Render the repository's Chinese meeting guide, with no online assets.

Authoring dependency: markdown-it-py. Run from any directory.
Data generation and scientific plots are separate (see README.md here).
"""
from __future__ import annotations

import base64
import html
from pathlib import Path

from markdown_it import MarkdownIt

HERE = Path(__file__).resolve().parent
DOCS = HERE.parent
SOURCE = DOCS / "REPO_GROUP_MEETING_ZH.md"


def text(x, y, lines, size=22, color="#142d3e", anchor="start"):
    spans = "".join(
        f'<tspan x="{x}" dy="{0 if i == 0 else size * 1.65}">{html.escape(line)}</tspan>'
        for i, line in enumerate(lines)
    )
    return f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{anchor}">{spans}</text>'


def box(x, y, w, h, title, detail, fill="#eff6fa"):
    return (
        f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="12" fill="{fill}" stroke="#bfd0dc"/>'
        + text(x + 22, y + 33, [title], 22)
        + text(x + 22, y + 62, detail, 17, "#43596a")
    )


def arrow(path, dashed=False):
    dash = ' stroke-dasharray="7 5"' if dashed else ""
    return f'<path d="{path}" fill="none" stroke="#577387" stroke-width="2.3"{dash} marker-end="url(#arrow)"/>'


def svg(width, height, title, content):
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img">'
        f'<title>{html.escape(title)}</title><rect width="100%" height="100%" fill="white"/>'
        '<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M 0 0 L 10 5 L 0 10 z" fill="#577387"/></marker></defs>'
        '<g font-family="Noto Sans CJK SC, Microsoft YaHei, sans-serif">'
        + content + '</g></svg>\n'
    )


def diagrams():
    content = text(38, 37, ["公开入口  C++ 标量接口 · 稳定 C ABI · Fortran 模块"], 23)
    content += '<rect x="24" y="70" width="600" height="580" rx="16" fill="#fbfdff" stroke="#bdd0df"/>'
    content += text(46, 105, ["独立库  局部物理与候选账本"], 23)
    nodes = [
        (130, "核数据与反应率", ["质量 / Q / 截面 / 热反应与束靶积分"]),
        (248, "燃料消耗与产物出生", ["共享燃料竞争 / 选中能量扣除 / 实验室系能谱"]),
        (366, "快粒子演化", ["S/T 库存 / 碰撞与扩散 / 指定逃逸 / 热灰交接"]),
        (484, "候选状态与守恒检查", ["热粒子 / Ue / Ui / 快粒子 / 中子 / 分项账本"]),
    ]
    for y, title, detail in nodes:
        content += box(46, y, 556, 88, title, detail)
    for y in (218, 336, 454):
        content += arrow(f"M 324 {y} V {y+28}")
    content += text(46, 616, ["可单独调用各层，也可选用组合 trial 接口"], 18)
    content += box(710, 130, 448, 146, "宿主提供输入与物理闭合", ["背景与网格 / 几何与边界", "加热补料 / 输运系数 / 模型选项"], "#f3f5f7")
    content += arrow("M 710 178 H 604")
    content += box(710, 328, 448, 115, "独立辅助算子", ["径向输运 / 做功 / 场与轨道", "表格 / 捕获重放 / 几何诊断"], "#f3f5f7")
    content += arrow("M 710 382 H 604", True)
    content += box(710, 500, 448, 130, "宿主共同接受或拒绝", ["热流体 + 几何 + 快粒子", "同一时间层提交，组织完整重启"], "#edf6f0")
    content += arrow("M 604 542 H 708")
    (HERE / "assets/architecture.svg").write_text(svg(1200, 680, "反应库与宿主责任边界", content))

    content = text(30, 38, ["一次接受步  可重复试算，累计量只提交一次"], 23)
    content += box(30, 85, 245, 104, "已接受状态", ["热状态 / 几何 / S+T"], "#edf6f0")
    content += box(320, 85, 245, 104, "计算候选", ["trial / stage"], "#eff6fa")
    content += box(610, 85, 245, 104, "检查物理与账本", ["有限性 / 域 / 守恒"], "#eff6fa")
    content += box(900, 85, 245, 104, "共同提交", ["commit / epoch + 1"], "#edf6f0")
    for x in (275, 565, 855):
        content += arrow(f"M {x} 137 H {x+43}")
    content += box(610, 265, 245, 102, "拒绝或重试", ["discard / 不累计"], "#fcf4e9")
    content += arrow("M 733 191 V 263")
    content += text(748, 228, ["未接受"], 16)
    content += arrow("M 610 317 H 153 V 191", True)
    content += text(225, 300, ["保持旧状态，从同一输入重新计算"], 18)
    content += arrow("M 1023 191 V 415 H 10 V 137 H 28")
    content += text(290, 449, ["接受后进入下一步；库上下文不能代替宿主的热状态与几何事务"], 18)
    (HERE / "assets/transaction.svg").write_text(svg(1180, 485, "候选状态与一次提交", content))


CSS = """
:root{--ink:#20303c;--muted:#526574;--blue:#165979;--line:#d9e3e9;--paper:#fff}
*{box-sizing:border-box}html{scroll-padding-top:35px}
body{margin:0;background:#f2f5f7;color:var(--ink);font:17px/1.9 'Noto Sans CJK SC','Microsoft YaHei','PingFang SC',sans-serif}
.toolbar{max-width:1360px;margin:22px auto 0;padding:0 30px;display:flex;justify-content:space-between;gap:15px;color:var(--muted);font-size:14px}
button{border:1px solid #afc2d0;border-radius:7px;padding:8px 18px;background:white;color:var(--ink);font:inherit;cursor:pointer}
.layout{max-width:1360px;display:grid;grid-template-columns:245px minmax(0,1fr);gap:30px;margin:22px auto 70px;padding:0 30px}
nav{position:sticky;top:25px;max-height:92vh;overflow-y:auto;align-self:start;font-size:13px;line-height:1.6}
nav strong{display:block;margin:6px 0 16px;font-size:16px}nav ol{list-style:none;padding:0;margin:0}nav li{margin:0 0 12px}nav a{color:#3a566a;text-decoration:none}
main{background:var(--paper);padding:48px 48px 65px;border:1px solid var(--line);border-radius:9px;min-width:0}
h1,h2,h3{color:#152d3e;line-height:1.45;scroll-margin-top:24px}h1{font-size:32px;margin:0 0 25px;letter-spacing:-.5px}h2{font-size:26px;margin:52px 0 21px;padding-top:10px}h3{font-size:20px;margin:31px 0 15px}p{margin:15px 0}a{color:var(--blue);text-underline-offset:3px}strong{font-weight:700}
img{max-width:100%;height:auto;display:block;margin:26px auto}table{width:100%;border-collapse:collapse;margin:24px 0;font-size:14px;line-height:1.7}th{background:#e9f1f6;text-align:left;font-weight:650;color:#19374b}td,th{padding:11px 12px;border:1px solid #cfdce5;vertical-align:top}tr:nth-child(even) td{background:#f8fafb}td:first-child{min-width:85px}
code{font:0.86em/1.7 'Noto Sans Mono CJK SC',Consolas,monospace;background:#f0f3f5;padding:2px 4px;border-radius:3px;overflow-wrap:anywhere}pre{background:#f4f7f9;border:1px solid #e0e8ed;border-radius:7px;padding:18px;overflow:auto;font-size:14px;line-height:1.65;white-space:pre-wrap;overflow-wrap:anywhere}pre code{padding:0;background:none;font:inherit}ul,ol{padding-left:25px}li{margin:8px 0}blockquote{margin:22px 0;border-left:4px solid #8eabbc;padding:1px 20px;background:#f7fafc}.footer{font-size:13px;color:var(--muted);margin-top:45px}
body.present{font-size:22px}body.present .layout{display:block;max-width:1200px}body.present nav{display:none}body.present table{font-size:18px}
@media(max-width:1000px){.layout{display:block;padding:0 15px}nav{position:static;max-height:none;margin:0 5px 25px}nav ol{columns:2}main{padding:32px 24px}.toolbar{padding:0 20px}h1{font-size:27px}}
@media(max-width:600px){nav ol{columns:1}body{font-size:16px}main{padding:24px 16px}table{font-size:12px}td,th{padding:7px}h2{font-size:23px}.toolbar>span{max-width:180px}}
@media print{@page{size:A4;margin:18mm 17mm}body{background:white;font-size:10.5pt;line-height:1.65}.layout{display:block;max-width:none;margin:0;padding:0}nav,.toolbar,.footer{display:none}main{padding:0;border:0;border-radius:0}h1{font-size:22pt}h2{font-size:16pt;margin-top:22pt;break-after:avoid}h3{font-size:12pt;break-after:avoid}p{orphans:3;widows:3}table{font-size:9pt;line-height:1.5}td,th{padding:6px 7px}tr,img,pre{break-inside:avoid}thead{display:table-header-group}pre{font-size:8.5pt}a{color:inherit}img{max-height:225mm;object-fit:contain}body.present{font-size:10.5pt}body.present table{font-size:9pt}}
"""


def render():
    diagrams()
    # Gnuplot emits trailing whitespace; keep generated assets diff-clean.
    for asset in (HERE / "assets").glob("*.svg"):
        asset.write_text("\n".join(line.rstrip() for line in asset.read_text().splitlines()).rstrip() + "\n")
    parser = MarkdownIt("commonmark", {"html": False}).enable("table")
    tokens = parser.parse(SOURCE.read_text())
    toc = []
    for i, token in enumerate(tokens):
        if token.type == "heading_open" and token.tag == "h2":
            title = tokens[i + 1].content
            anchor = "section-" + str(len(toc) + 1)
            token.attrSet("id", anchor)
            toc.append(f'<li><a href="#{anchor}">{html.escape(title)}</a></li>')
        if token.type == "inline":
            for child in token.children or []:
                if child.type == "image":
                    src = child.attrGet("src")
                    path = DOCS / src
                    child.attrSet("src", "data:image/svg+xml;base64," + base64.b64encode(path.read_bytes()).decode())
    body = parser.renderer.render(tokens, parser.options, {})
    output = (
        '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<title>pB11_reaction 功能与实现组会讲解</title><style>' + CSS + '</style></head><body>'
        '<div class="toolbar"><span>pB11_reaction · 组会讲解 · 2026-10-25</span><div>'
        '<button id="present" type="button">放大阅读</button> <button id="print" type="button">打印</button></div></div>'
        '<div class="layout"><nav aria-label="章节目录"><strong>内容导航</strong><ol>' + ''.join(toc)
        + '</ol></nav><main>' + body
        + '<p class="footer">文档版本基准 9453a6e · 图表已嵌入，可离线阅读</p></main></div>'
        '<script>document.getElementById("present").onclick=()=>{document.body.classList.toggle("present");document.getElementById("present").textContent=document.body.classList.contains("present")?"普通阅读":"放大阅读"};document.getElementById("print").onclick=()=>window.print();</script>'
        '</body></html>\n'
    )
    path = DOCS / "REPO_GROUP_MEETING_ZH.html"
    path.write_text(output)
    print(f"Created {path}: {len(toc)} sections, {len(output.encode())} bytes")


if __name__ == "__main__":
    render()
