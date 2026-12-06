#!/usr/bin/env python3
"""
使用 openconf 对 SDF 文件中的分子进行构象搜索。

用法示例:
    python run_openconf.py input.sdf -o conformers.sdf
    python run_openconf.py input.sdf -o out.sdf --preset docking --max-out 100
    python run_openconf.py input.sdf -o out.sdf --preset ensemble --seed 42
"""

import argparse
import sys
from pathlib import Path

from rdkit import Chem
from openconf import generate_conformers, preset_config, ConformerConfig


def parse_args():
    p = argparse.ArgumentParser(
        description="使用 openconf 对 SDF 文件中的分子生成构象。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("input_sdf", type=Path, help="输入的 SDF 文件路径")
    p.add_argument("-o", "--output", type=Path, default=Path("conformers.sdf"),
                   help="输出 SDF 文件路径")
    p.add_argument("--preset", default="ensemble",
                   choices=["rapid", "ensemble", "spectroscopic", "docking",
                            "analogue", "macrocycle", "transition_metal"],
                   help="openconf 预设配置")
    p.add_argument("--max-out", type=int, default=None,
                   help="每个分子最多返回的构象数（覆盖预设值）")
    p.add_argument("--n-steps", type=int, default=None,
                   help="探索步数（覆盖预设值）")
    p.add_argument("--pool-max", type=int, default=None,
                   help="内部构象池大小（覆盖预设值）")
    p.add_argument("--energy-window", type=float, default=None,
                   help="能量窗口 (kcal/mol)，覆盖预设值")
    p.add_argument("--seed", type=int, default=42,
                   help="随机种子，保证可复现")
    p.add_argument("--all-conformers", action="store_true",
                   help="将每个分子的所有构象写入输出 SDF（默认只写最终选出的）")
    return p.parse_args()


def build_config(args) -> ConformerConfig:
    """基于预设构建配置，并用命令行参数覆盖。"""
    config = preset_config(args.preset)
    config.random_seed = args.seed
    if args.max_out is not None:
        config.max_out = args.max_out
    if args.n_steps is not None:
        config.n_steps = args.n_steps
    if args.pool_max is not None:
        config.pool_max = args.pool_max
    if args.energy_window is not None:
        config.energy_window_kcal = args.energy_window
    return config


def main():
    args = parse_args()

    if not args.input_sdf.exists():
        sys.exit(f"错误: 输入文件不存在: {args.input_sdf}")

    supplier = Chem.SDMolSupplier(str(args.input_sdf), removeHs=False)
    config = build_config(args)

    writer = Chem.SDWriter(str(args.output))
    total_mols = 0
    total_confs = 0

    for idx, mol in enumerate(supplier):
        if mol is None:
            print(f"[警告] 第 {idx} 条记录无法解析，跳过。", file=sys.stderr)
            continue

        name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"mol_{idx}"
        try:
            ensemble = generate_conformers(mol, config=config)
        except Exception as e:
            print(f"[错误] {name} 构象生成失败: {e}", file=sys.stderr)
            continue

        n_conf = ensemble.n_conformers
        total_mols += 1
        total_confs += n_conf
        print(f"[{idx}] {name}: 生成 {n_conf} 个构象")

        # 将构象写回分子并输出
        # ConformerEnsemble 提供 to_sdf，但这里逐分子写出以便追加标题信息
        for conf_mol in ensemble.to_mols() if hasattr(ensemble, "to_mols") else []:
            writer.write(conf_mol)

        # 若库版本没有 to_mols，则退回到整 ensemble 写临时文件再合并
        if not hasattr(ensemble, "to_mols"):
            tmp = Path(f"._tmp_{idx}.sdf")
            ensemble.to_sdf(str(tmp))
            for m in Chem.SDMolSupplier(str(tmp), removeHs=False):
                if m is not None:
                    writer.write(m)
            tmp.unlink(missing_ok=True)

    writer.close()
    print(f"\n完成: 处理 {total_mols} 个分子，共 {total_confs} 个构象 -> {args.output}")


if __name__ == "__main__":
    main()
