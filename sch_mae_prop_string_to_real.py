#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
把 .mae 文件里的指定用户性质转成 real（浮点数）类型。

为什么需要：Field-Based QSAR 的 "Choose an activity property" 列表只收录
可作为数值使用的性质（real / integer）。如果 pIC50 是从 SDF/CSV 导入的，
它会是字符串性质（键名 s_pIC50），于是既不出现在该列表里、也无法在面板
中改成别的列。

本脚本读入 .mae，把目标性质复制为 r_<name>（real），可选删除原字符串列，
输出新的 .mae，并在最后重新读取做一次类型校验。

用法（必须用 Schrödinger 自带的 Python）：
  Windows :  "%SCHRODINGER%\\python.exe" mae_property_to_real.py in.mae -o out.mae --prop pIC50
  Linux   :  $SCHRODINGER/python mae_property_to_real.py in.mae -o out.mae --prop pIC50

常用：
  --list-props            只打印第一条结构的全部性质键名，用于确认真实键名
  --censor skip|bound     形如 ">5.0" / "<1" 的处理（默认 skip 跳过）
  --compute-from uM       当原列是线性 IC50 时，顺便算 pIC50 = -log10(IC50[M])
  --drop-old              输出文件里删掉原字符串性质（默认保留，便于对照）
  --report out.csv        逐条结构的处理报告
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import sys

try:
    from schrodinger import structure
except ImportError:  # 允许在无 Schrödinger 环境里做语法/参数检查
    structure = None


PREFIXES = ("s_", "r_", "i_", "b_")
NUM_RE = re.compile(r"^\s*([<>≤≥~≈])?\s*(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*$")
NA_TOKENS = {"", "na", "n/a", "n.d", "n.d.", "nd", "none", "null", "-", "?", "--"}
UNIT_FACTOR = {"M": 1.0, "mM": 1e-3, "uM": 1e-6, "UM": 1e-6, "µM": 1e-6, "nM": 1e-9}


def body(key: str) -> str:
    """去掉类型前缀，返回性质名。"""
    return key[2:] if key[:2] in PREFIXES else key


def find_keys(st, name: str):
    """找出所有性质名等于/后缀匹配 name 的键（大小写不敏感）。"""
    target = name.lower().strip()
    hits = []
    for k in st.property.keys():
        b = body(k).lower()
        if b == target or b.endswith("_" + target) or b.endswith("." + target):
            hits.append(k)
    # 优先用字符串列作数据源（要转的本来就是它），其次才是已存在的 real 列
    hits.sort(key=lambda k: (0 if k.startswith("s_") else 1, len(k)))
    return hits


def parse_value(raw, censor: str):
    """返回 (数值, 标记)。标记: exact / censored_bound / censored_skipped / missing / nonnumeric"""
    if raw is None:
        return None, "missing"
    s = str(raw).strip().replace("\u2212", "-").replace("\u2013", "-").replace(",", ".")
    if s.lower() in NA_TOKENS:
        return None, "missing"

    m = NUM_RE.match(s)
    if not m:
        return None, "nonnumeric"

    op, num = m.group(1), m.group(2)
    val = float(num)
    if op is None:
        return val, "exact"

    # 有比较符（>, <, ~ ...）：说明是截断值
    if censor == "bound":
        return val, "censored_bound"
    return None, "censored_skipped"


def convert(inp: str, out: str, prop: str, new_name: str | None, product: str,
            censor: str, compute_from: str | None, drop_old: bool, report: str | None):
    name = prop.strip()                     # 用来匹配源列（如 s_sd_pIC50）
    out_name = (new_name or name).strip()   # 写出的 real 性质名
    # m2io 要求键名格式 <type>_<product>_<name>，用户自定义性质 product 用 user
    out_key = f"r_{product}_{out_name}"
    factor = UNIT_FACTOR[compute_from] if compute_from else None
    first_key = None

    stats = {"total": 0, "ok": 0, "missing_key": 0, "missing": 0,
             "nonnumeric": 0, "censored_skipped": 0, "censored_bound": 0,
             "bad_ic50": 0}
    rows = []
    values = []

    reader = structure.StructureReader(inp)
    writer = structure.StructureWriter(out)

    try:
        for st in reader:
            stats["total"] += 1
            title = st.property.get("s_m_title", f"entry_{stats['total']}")
            keys = find_keys(st, name)

            if not keys:
                stats["missing_key"] += 1
                rows.append([title, "", "", "no-such-property", ""])
                writer.append(st)
                continue

            key = keys[0]
            if first_key is None:
                first_key = key
            val, flag = parse_value(st.property.get(key), censor)

            if val is None:
                stats[flag] = stats.get(flag, 0) + 1
                rows.append([title, key, str(st.property.get(key)), flag, ""])
                writer.append(st)
                continue

            if factor is not None:
                if val <= 0:
                    stats["bad_ic50"] += 1
                    rows.append([title, key, str(val), "nonpositive-ic50", ""])
                    writer.append(st)
                    continue
                val = -math.log10(val * factor)

            st.property[out_key] = float(val)
            if drop_old and key != out_key:
                del st.property[key]

            stats["ok"] += 1
            values.append(val)
            rows.append([title, key, str(st.property.get(key, val)), flag, f"{val:.4f}"])
            writer.append(st)
    finally:
        reader.close()
        writer.close()

    # 报告
    if report:
        with open(report, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            w.writerow(["Title", "MatchedKey", "RawValue", "Flag", "NewRealValue"])
            w.writerows(rows)

    print(f"匹配到的源键    : {first_key}")
    print(f"写出的 real 性质: {out_key}")

    print(f"结构总数        : {stats['total']}")
    print(f"成功写入 real   : {stats['ok']}")
    print(f"找不到该性质    : {stats['missing_key']}")
    print(f"空值/缺失       : {stats['missing']}")
    print(f"非数值文本      : {stats['nonnumeric']}")
    print(f"截断值(已跳过)  : {stats['censored_skipped']}")
    print(f"截断值(取边界)  : {stats['censored_bound']}")
    if values:
        print(f"pIC50 范围      : {min(values):.3f} ~ {max(values):.3f}"
              f"  (跨度 {max(values) - min(values):.2f} log)")
        if max(values) - min(values) < 2.0:
            print("警告: 活性跨度不足 2 个 log 单位，PLS 模型的 q² 很难做上去，"
                  "这属于数据本身的问题。")

    # 类型校验：重新读一遍输出文件
    n = real = 0
    for st in structure.StructureReader(out):
        n += 1
        for k in st.property.keys():
            b = body(k).lower()
            if k.startswith("r_") and (b == out_name.lower() or b.endswith("_" + out_name.lower())):
                real += 1
                break
    print(f"校验: {out} 共 {n} 条结构，其中带 real 性质的有 {real} 条")
    if real == 0:
        print("校验失败: 输出文件里没有 real 性质。请把上面的输出发出来再排查。")
        return 1
    return 0


def list_props(inp: str):
    for st in structure.StructureReader(inp):
        print(f"# {st.property.get('s_m_title', '?')}  ({st.atom_total} atoms)")
        for k in sorted(st.property.keys()):
            v = st.property.get(k)
            print(f"  {k:<40} {type(v).__name__:<8} {v!r}")
        return 0
    print("文件里没有结构")
    return 1


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="把 .mae 里的指定性质转成 real 类型（供 Field-Based QSAR 选作 Activity）")
    ap.add_argument("inp", help="输入 .mae")
    ap.add_argument("-o", "--out", help="输出 .mae（默认 <输入名>_real.mae）")
    ap.add_argument("--prop", default="pIC50",
                    help="源性质名，不带类型前缀；也支持后缀匹配，如 pIC50 可匹配 s_sd_pIC50")
    ap.add_argument("--new-name", default=None,
                    help="写出的 real 性质名（默认与 --prop 相同）")
    ap.add_argument("--product", default="user",
                    help="属性键的 product 段，用户自定义性质用 user（默认）")
    ap.add_argument("--censor", choices=["skip", "bound"], default="skip",
                    help="'>5.0' 之类截断值：skip 跳过 / bound 取边界数值")
    ap.add_argument("--compute-from", choices=list(UNIT_FACTOR), default=None,
                    help="原列是线性 IC50 时，指定其单位，脚本自行算 pIC50")
    ap.add_argument("--drop-old", action="store_true",
                    help="输出文件里删除原字符串性质")
    ap.add_argument("--report", help="逐条处理报告 CSV 路径")
    ap.add_argument("--list-props", action="store_true",
                    help="只打印第一条结构的性质键名后退出")
    args = ap.parse_args(argv)

    if structure is None:
        print("错误: 无法 import schrodinger。请用 Schrödinger 自带的 Python 运行本脚本：\n"
              '  "%SCHRODINGER%\\python.exe" mae_property_to_real.py ...')
        return 2
    if not os.path.exists(args.inp):
        print(f"错误: 输入文件不存在: {args.inp}")
        return 2
    if args.list_props:
        return list_props(args.inp)

    out = args.out or (os.path.splitext(args.inp)[0] + "_real.mae")
    if os.path.abspath(out) == os.path.abspath(args.inp):
        print("错误: 输出不能覆盖输入。请换一个 -o 路径，改完再决定是否替换原文件。")
        return 2
    return convert(args.inp, out, args.prop, args.new_name, args.product,
                   args.censor, args.compute_from, args.drop_old, args.report)


if __name__ == "__main__":
    sys.exit(main())
