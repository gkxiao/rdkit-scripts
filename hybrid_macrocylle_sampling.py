#!/usr/bin/env python3
"""
混合大环构象采样：RDKit ETKDGv3 广域播种 + openconf macrocycle 局部精修。
模仿 Schrodinger macrocycle_conformational_sampling 的 SA -> LLMOD 双层策略。

用法示例:
    python hybrid_macrocycle_sampling.py A.sdf -o A_confs_hybrid.sdf \
        --min-ring 11 --prune-rms 0.5 \
        --n-etkdg 200 --n-seeds 10 --n-final 100 \
        --rmsd-cutoff 0.75 --energy-window 15
"""

import argparse
import tempfile
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from openconf import generate_conformers, preset_config


def parse_args():
    p = argparse.ArgumentParser(
        description="混合大环构象采样：ETKDGv3 播种 + openconf macrocycle 精修。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("input_sdf", type=Path, help="输入 SDF 文件")
    p.add_argument("-o", "--output", type=Path, default=Path("hybrid_out.sdf"),
                   help="输出 SDF 文件")

    # ETKDG 播种阶段
    p.add_argument("--n-etkdg", type=int, default=200,
                   help="ETKDGv3 生成的初始构象数（广域播种）")
    p.add_argument("--prune-rms", type=float, default=1.0,
                   help="ETKDG 嵌入阶段粗去重的 RMSD 阈值 (Å)，"
                        "越小保留越多相似构象，默认 1.0")

    # openconf 精修阶段
    p.add_argument("--n-seeds", type=int, default=10,
                   help="从 ETKDG 构象中选出的 openconf 种子数")
    p.add_argument("--n-final", type=int, default=50,
                   help="每个种子经 openconf 精修后保留的构象数上限")

    # 最终筛选
    p.add_argument("--rmsd-cutoff", type=float, default=0.75,
                   help="最终去重的 RMSD 阈值 (Å)")
    p.add_argument("--energy-window", type=float, default=15.0,
                   help="能量窗口 (kcal/mol)")

    # 其他
    p.add_argument("--seed", type=int, default=42, help="随机种子")
    p.add_argument("--min-ring", type=int, default=12,
                   help="判定大环的最小环尺寸")
    p.add_argument("--force", action="store_true",
                   help="无论是否检测到大环，都走混合流程")
    return p.parse_args()


def ring_sizes(mol):
    """安全获取环尺寸；必要时重新初始化环信息。"""
    ri = mol.GetRingInfo()
    if not ri.AtomRings():
        Chem.FastFindRings(mol)
        ri = mol.GetRingInfo()
    return [len(r) for r in ri.AtomRings()]


def has_macrocycle(mol, min_ring=12):
    return any(s >= min_ring for s in ring_sizes(mol))


def ensemble_to_mols(ensemble):
    """把 ConformerEnsemble 转成 RDKit Mol 列表（经临时 SDF）。"""
    with tempfile.NamedTemporaryFile(suffix=".sdf", delete=False) as tmp:
        tmp_path = tmp.name
    try:
        ensemble.to_sdf(tmp_path)
        mols = [m for m in Chem.SDMolSupplier(tmp_path, removeHs=False)
                if m is not None]
    finally:
        Path(tmp_path).unlink(missing_ok=True)
    return mols


def prune_by_rmsd(mols, cutoff):
    """贪心 RMSD 去重：按能量升序，保留与已选构象 RMSD > cutoff 的。"""
    def get_energy(m):
        for prop in ("MMFF94s_Energy", "MMFF_Energy", "Energy"):
            if m.HasProp(prop):
                try:
                    return float(m.GetProp(prop))
                except ValueError:
                    continue
        return 0.0

    mols_sorted = sorted(mols, key=get_energy)
    kept = []
    for m in mols_sorted:
        redundant = False
        for k in kept:
            try:
                if rdMolAlign.GetBestRMS(m, k) < cutoff:
                    redundant = True
                    break
            except Exception:
                pass
        if not redundant:
            kept.append(m)
    return kept


def main():
    args = parse_args()
    suppl = Chem.SDMolSupplier(str(args.input_sdf), removeHs=False, sanitize=True)
    writer = Chem.SDWriter(str(args.output))

    for idx, mol in enumerate(suppl):
        if mol is None:
            print(f"[{idx}] 无法解析，跳过")
            continue
        name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"mol_{idx}"
        sizes = ring_sizes(mol)
        is_macro = has_macrocycle(mol, args.min_ring)
        print(f"[{idx}] {name}: 环尺寸={sizes or '无环'}, "
              f"大环判定={'是' if is_macro else '否'}")

        # ---------- 非大环分支：openconf ensemble 预设 ----------
        if not is_macro and not args.force:
            print(f"  走 openconf ensemble 预设")
            config = preset_config("ensemble")
            config.random_seed = args.seed
            config.max_out = args.n_final
            config.energy_window_kcal = args.energy_window
            try:
                ens = generate_conformers(mol, config=config)
            except Exception as e:
                print(f"  [错误] openconf 失败: {e}")
                continue
            mols = ensemble_to_mols(ens)
            mols = prune_by_rmsd(mols, args.rmsd_cutoff)
            for m in mols:
                m.SetProp("_Name", name)
                writer.write(m)
            print(f"  最终 {len(mols)} 个构象")
            continue

        # ---------- 大环分支：混合流程 ----------
        print(f"  启动混合策略 (pruneRmsThresh={args.prune_rms} Å)")
        mol_h = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = args.seed
        params.useMacrocycleTorsions = True
        params.useMacrocycle14config = True
        params.pruneRmsThresh = args.prune_rms
        params.numThreads = 0

        cids = AllChem.EmbedMultipleConfs(mol_h, numConfs=args.n_etkdg, params=params)
        if not cids:
            print(f"  [警告] ETKDG 嵌入失败，回退 openconf macrocycle")
            config = preset_config("macrocycle")
            config.random_seed = args.seed
            config.max_out = args.n_final
            config.energy_window_kcal = args.energy_window
            try:
                ens = generate_conformers(mol, config=config)
                mols = ensemble_to_mols(ens)
                mols = prune_by_rmsd(mols, args.rmsd_cutoff)
            except Exception as e:
                print(f"  [错误] openconf 也失败: {e}")
                continue
            for m in mols:
                m.SetProp("_Name", name)
                writer.write(m)
            print(f"  最终 {len(mols)} 个构象")
            continue

        # MMFF 预优化，得到合理起始能量
        results = AllChem.MMFFOptimizeMoleculeConfs(mol_h, maxIters=200)
        energies = [e for _, e in results]
        sorted_idx = sorted(range(len(energies)), key=lambda i: energies[i])
        seed_indices = sorted_idx[:args.n_seeds]
        print(f"  ETKDG {len(cids)} 个，选出 {len(seed_indices)} 个低能种子")

        # ---------- openconf macrocycle 精修 ----------
        all_conformers = []
        for si, cid in enumerate(seed_indices):
            seed_mol = Chem.Mol(mol_h)
            seed_mol.RemoveAllConformers()
            seed_mol.AddConformer(mol_h.GetConformer(cid), assignId=True)

            config = preset_config("macrocycle")
            config.max_out = args.n_final
            config.random_seed = args.seed + si
            config.energy_window_kcal = args.energy_window

            try:
                ens = generate_conformers(seed_mol, config=config)
                confs = ensemble_to_mols(ens)
                all_conformers.extend(confs)
                print(f"    种子 {si + 1}/{len(seed_indices)}: {len(confs)} 个")
            except Exception as e:
                print(f"    [警告] 种子 {si + 1} 失败: {e}")

        if not all_conformers:
            print(f"  [错误] {name} 无最终构象")
            continue

        # ---------- 最终去重 ----------
        final_mols = prune_by_rmsd(all_conformers, args.rmsd_cutoff)
        print(f"  最终 {len(final_mols)} 个非冗余构象 "
              f"(RMSD cutoff {args.rmsd_cutoff} Å)")
        for m in final_mols:
            m.SetProp("_Name", name)
            writer.write(m)

    writer.close()
    print(f"完成 -> {args.output}")


if __name__ == "__main__":
    main()
