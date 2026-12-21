#!/usr/bin/env python3
"""
ChEMBL数据库查询工具 - 命令行版本
支持通过UniProt AC或基因名查询靶标活性数据
增强功能：包含parent molecule信息和parent SMILES

用法示例:
    python chembl_query.py -u P00533
    python chembl_query.py --uniprotac P00533
    python chembl_query.py -u P00533 -t IC50 -m 10000
    python chembl_query.py -u P00533 --activity-types IC50 Ki Kd --max-rows 50000
    python chembl_query.py -g EGFR --organism "Homo sapiens"
    python chembl_query.py -u P00533 -o output.csv --no-batch
"""

import sqlite3
import pandas as pd
import time
import argparse
import sys
import os
from datetime import datetime
from pathlib import Path

class ChemblQueryOptimizer:
    """ChEMBL数据库高效查询器"""

    def __init__(self, db_path):
        self.db_path = db_path
        self.conn = None

    def connect(self):
        """建立优化的数据库连接"""
        if not os.path.exists(self.db_path):
            raise FileNotFoundError(f"数据库文件不存在: {self.db_path}")

        self.conn = sqlite3.connect(self.db_path)

        # 性能优化设置
        self.conn.execute("PRAGMA journal_mode=WAL")
        self.conn.execute("PRAGMA synchronous=OFF")
        self.conn.execute("PRAGMA cache_size=-2000000")
        self.conn.execute("PRAGMA temp_store=MEMORY")
        self.conn.execute("PRAGMA mmap_size=268435456")
        self.conn.execute("PRAGMA page_size=4096")
        self.conn.execute("PRAGMA query_only=ON")

    def close(self):
        """关闭连接"""
        if self.conn:
            self.conn.close()

    def search_targets(self, keyword, organism=None):
        """搜索靶标"""
        query = """
        SELECT td.tid, td.chembl_id, td.pref_name, td.organism,
               cs.accession, cs.description
        FROM target_dictionary td
        LEFT JOIN target_components tc ON td.tid = tc.tid
        LEFT JOIN component_sequences cs ON tc.component_id = cs.component_id
        WHERE (td.pref_name LIKE ? OR td.chembl_id LIKE ?
               OR cs.accession LIKE ? OR cs.description LIKE ?)
        """
        params = [f'%{keyword}%'] * 4

        if organism:
            query += " AND td.organism LIKE ?"
            params.append(f'%{organism}%')

        query += " LIMIT 20"

        cursor = self.conn.execute(query, params)
        results = []

        for row in cursor:
            results.append({
                'tid': row[0],
                'chembl_id': row[1],
                'pref_name': row[2],
                'organism': row[3],
                'accession': row[4],
                'description': row[5]
            })

        return results

    def get_target_by_uniprot(self, uniprot_ac):
        """通过UniProt AC获取靶标信息"""
        query = """
        SELECT td.tid, td.chembl_id, td.pref_name, td.organism,
               cs.accession, cs.description
        FROM component_sequences cs
        JOIN target_components tc ON cs.component_id = tc.component_id
        JOIN target_dictionary td ON tc.tid = td.tid
        WHERE cs.accession = ?
        LIMIT 1
        """

        cursor = self.conn.execute(query, (uniprot_ac,))
        row = cursor.fetchone()

        if row:
            return {
                'tid': row[0],
                'chembl_id': row[1],
                'pref_name': row[2],
                'organism': row[3],
                'accession': row[4],
                'description': row[5]
            }
        return None

    def get_target_by_gene(self, gene_name, organism=None):
        """通过基因名获取靶标信息"""
        query = """
        SELECT td.tid, td.chembl_id, td.pref_name, td.organism,
               cs.accession, cs.description
        FROM target_dictionary td
        JOIN target_components tc ON td.tid = tc.tid
        JOIN component_sequences cs ON tc.component_id = cs.component_id
        WHERE td.pref_name LIKE ?
        """
        params = [f'%{gene_name}%']

        if organism:
            query += " AND td.organism LIKE ?"
            params.append(f'%{organism}%')

        query += " LIMIT 10"

        cursor = self.conn.execute(query, params)
        results = []

        for row in cursor:
            results.append({
                'tid': row[0],
                'chembl_id': row[1],
                'pref_name': row[2],
                'organism': row[3],
                'accession': row[4],
                'description': row[5]
            })

        return results

    def get_activities_batch(self, tid, batch_size=10000, max_rows=None):
        """分批获取活性数据（包含parent molecule信息）"""

        # 获取总数
        count_query = """
        SELECT COUNT(*)
        FROM activities act
        JOIN assays a ON act.assay_id = a.assay_id
        WHERE a.tid = ? AND act.standard_value IS NOT NULL
        """

        total_count = self.conn.execute(count_query, (tid,)).fetchone()[0]
        print(f"总活性记录数: {total_count:,}")

        if max_rows and max_rows < total_count:
            total_count = max_rows
            print(f"限制返回: {max_rows:,} 条")

        query = """
        SELECT
            md.chembl_id,
            md.pref_name,
            md.molregno,
            cs.canonical_smiles AS smiles,
            cs.standard_inchi_key AS standard_inchi_key,
            parent_md.chembl_id AS parent_chembl_id,
            parent_md.pref_name AS parent_pref_name,
            parent_md.molregno AS parent_molregno,
            parent_cs.canonical_smiles AS parent_smiles,
            parent_cs.standard_inchi_key AS parent_standard_inchi_key,
            act.standard_type,
            act.standard_relation,
            act.standard_value,
            act.standard_units,
            act.pchembl_value,
            a.assay_type,
            a.description,
            doc.pubmed_id
        FROM activities act
        JOIN assays a ON act.assay_id = a.assay_id
        JOIN molecule_dictionary md ON act.molregno = md.molregno
        LEFT JOIN compound_structures cs ON md.molregno = cs.molregno
        LEFT JOIN molecule_hierarchy mh ON md.molregno = mh.molregno
        LEFT JOIN molecule_dictionary parent_md ON mh.parent_molregno = parent_md.molregno
        LEFT JOIN compound_structures parent_cs ON parent_md.molregno = parent_cs.molregno
        LEFT JOIN docs doc ON a.doc_id = doc.doc_id
        WHERE a.tid = ?
            AND act.standard_value IS NOT NULL
            AND act.standard_type IS NOT NULL
        ORDER BY act.standard_value ASC
        LIMIT ?
        """

        all_data = []
        offset = 0

        print("开始分批获取数据...")
        start_time = time.time()

        while offset < total_count:
            current_batch = min(batch_size, total_count - offset)
            batch_query = query + f" OFFSET {offset}"

            try:
                batch_start = time.time()
                df_batch = pd.read_sql_query(
                    batch_query,
                    self.conn,
                    params=(tid, current_batch)
                )

                all_data.append(df_batch)

                batch_time = time.time() - batch_start
                progress = min(100, (offset + current_batch) / total_count * 100)

                print(f"进度: {progress:.1f}% | "
                      f"批次: {len(df_batch):,}条 | "
                      f"耗时: {batch_time:.2f}秒 | "
                      f"累计: {sum(len(d) for d in all_data):,}条")

                offset += current_batch

            except Exception as e:
                print(f"批次获取失败 (offset={offset}): {e}")
                break

        total_time = time.time() - start_time

        if all_data:
            result_df = pd.concat(all_data, ignore_index=True)
            print(f"\n✓ 数据获取完成！")
            print(f"  总记录: {len(result_df):,}")
            print(f"  总耗时: {total_time:.2f}秒")
            print(f"  平均速度: {len(result_df)/total_time:.0f} 条/秒")
            return result_df
        else:
            return pd.DataFrame()

    def get_activities_optimized(self, tid, activity_types=None,
                                value_range=None, max_rows=50000):
        """优化的活性数据查询（包含parent molecule信息）"""

        conditions = ["a.tid = ?", "act.standard_value IS NOT NULL"]
        params = [tid]

        if activity_types:
            placeholders = ','.join(['?'] * len(activity_types))
            conditions.append(f"act.standard_type IN ({placeholders})")
            params.extend(activity_types)

        if value_range:
            if value_range[0] is not None:
                conditions.append("act.standard_value >= ?")
                params.append(value_range[0])
            if value_range[1] is not None:
                conditions.append("act.standard_value <= ?")
                params.append(value_range[1])

        where_clause = " AND ".join(conditions)

        query = f"""
        SELECT
            md.chembl_id,
            md.pref_name,
            md.molregno,
            cs.canonical_smiles AS smiles,
            cs.standard_inchi_key AS standard_inchi_key,
            parent_md.chembl_id AS parent_chembl_id,
            parent_md.pref_name AS parent_pref_name,
            parent_md.molregno AS parent_molregno,
            parent_cs.canonical_smiles AS parent_smiles,
            parent_cs.standard_inchi_key AS parent_standard_inchi_key,
            act.standard_type,
            act.standard_value,
            act.standard_units,
            act.pchembl_value,
            act.standard_relation,
            a.assay_type,
            a.description
        FROM activities act
        JOIN assays a ON act.assay_id = a.assay_id
        JOIN molecule_dictionary md ON act.molregno = md.molregno
        LEFT JOIN compound_structures cs ON md.molregno = cs.molregno
        LEFT JOIN molecule_hierarchy mh ON md.molregno = mh.molregno
        LEFT JOIN molecule_dictionary parent_md ON mh.parent_molregno = parent_md.molregno
        LEFT JOIN compound_structures parent_cs ON parent_md.molregno = parent_cs.molregno
        WHERE {where_clause}
        ORDER BY act.standard_value ASC
        LIMIT ?
        """

        params.append(max_rows)

        print(f"执行优化查询...")
        start_time = time.time()

        df = pd.read_sql_query(query, self.conn, params=params)

        elapsed = time.time() - start_time
        print(f"✓ 查询完成: {len(df):,}条记录, 耗时{elapsed:.2f}秒")

        return df

    def get_parent_molecule_info(self, molregno):
        """获取单个分子的parent molecule信息"""
        query = """
        SELECT
            parent_md.chembl_id AS parent_chembl_id,
            parent_md.pref_name AS parent_pref_name,
            parent_md.molregno AS parent_molregno,
            parent_cs.canonical_smiles AS parent_smiles,
            parent_cs.standard_inchi_key AS parent_standard_inchi_key
        FROM molecule_hierarchy mh
        JOIN molecule_dictionary parent_md ON mh.parent_molregno = parent_md.molregno
        LEFT JOIN compound_structures parent_cs ON parent_md.molregno = parent_cs.molregno
        WHERE mh.molregno = ?
        """

        cursor = self.conn.execute(query, (molregno,))
        row = cursor.fetchone()

        if row:
            return {
                'parent_chembl_id': row[0],
                'parent_pref_name': row[1],
                'parent_molregno': row[2],
                'parent_smiles': row[3],
                'parent_standard_inchi_key': row[4]
            }
        return None

    def get_molecule_hierarchy_info(self, molregno):
        """获取分子的层级关系信息"""
        query = """
        SELECT
            mh.parent_molregno,
            parent_md.chembl_id AS parent_chembl_id,
            parent_md.pref_name AS parent_pref_name,
            parent_cs.canonical_smiles AS parent_smiles,
            mh.active_molregno,
            active_md.chembl_id AS active_chembl_id,
            active_md.pref_name AS active_pref_name,
            active_cs.canonical_smiles AS active_smiles
        FROM molecule_hierarchy mh
        LEFT JOIN molecule_dictionary parent_md ON mh.parent_molregno = parent_md.molregno
        LEFT JOIN compound_structures parent_cs ON parent_md.molregno = parent_cs.molregno
        LEFT JOIN molecule_dictionary active_md ON mh.active_molregno = active_md.molregno
        LEFT JOIN compound_structures active_cs ON active_md.molregno = active_cs.molregno
        WHERE mh.molregno = ?
        """

        cursor = self.conn.execute(query, (molregno,))
        row = cursor.fetchone()

        if row:
            return {
                'parent_molregno': row[0],
                'parent_chembl_id': row[1],
                'parent_pref_name': row[2],
                'parent_smiles': row[3],
                'active_molregno': row[4],
                'active_chembl_id': row[5],
                'active_pref_name': row[6],
                'active_smiles': row[7]
            }
        return None

def analyze_activities(df, target_info):
    """分析活性数据"""
    if df.empty:
        print("无数据可分析")
        return

    print("\n" + "="*60)
    print(f"靶标: {target_info['pref_name']} ({target_info['chembl_id']})")
    print(f"物种: {target_info['organism']}")
    if target_info.get('accession'):
        print(f"UniProt: {target_info['accession']}")
    print("="*60)

    # 基本统计
    print(f"\n数据概览:")
    print(f"  总记录数: {len(df):,}")
    print(f"  唯一化合物: {df['chembl_id'].nunique():,}")

    # Parent molecule统计
    if 'parent_chembl_id' in df.columns:
        parent_count = df['parent_chembl_id'].notna().sum()
        unique_parents = df['parent_chembl_id'].nunique()
        print(f"  有parent molecule的记录: {parent_count:,}")
        print(f"  唯一parent molecule: {unique_parents:,}")

        # 有parent SMILES的记录
        if 'parent_smiles' in df.columns:
            parent_smiles_count = df['parent_smiles'].notna().sum()
            print(f"  有parent SMILES的记录: {parent_smiles_count:,}")

    print(f"  活性类型: {df['standard_type'].nunique()}")

    # 活性类型分布
    print(f"\n活性类型分布 (Top 10):")
    type_dist = df['standard_type'].value_counts().head(10)
    for atype, count in type_dist.items():
        print(f"  {atype}: {count:,}")

    # 活性值统计
    if 'standard_value' in df.columns:
        print(f"\n活性值统计:")
        print(f"  最小值: {df['standard_value'].min():.2f}")
        print(f"  最大值: {df['standard_value'].max():.2f}")
        print(f"  中位数: {df['standard_value'].median():.2f}")
        print(f"  平均值: {df['standard_value'].mean():.2f}")

    # 最活跃的化合物
    if 'pchembl_value' in df.columns and not df['pchembl_value'].isna().all():
        print(f"\n最活跃的化合物 (Top 5):")
        top_active = df.nlargest(5, 'pchembl_value')[
            ['chembl_id', 'pref_name', 'standard_type',
             'standard_value', 'standard_units', 'pchembl_value',
             'parent_chembl_id', 'parent_smiles']
        ]
        for idx, row in top_active.iterrows():
            print(f"  {row['chembl_id']}: {row['pref_name']} - "
                  f"{row['standard_type']} = {row['standard_value']} "
                  f"{row['standard_units']} (pChEMBL: {row['pchembl_value']:.1f})")
            if pd.notna(row.get('parent_chembl_id')):
                print(f"    Parent: {row['parent_chembl_id']}")
                if pd.notna(row.get('parent_smiles')):
                    smiles_preview = str(row['parent_smiles'])[:80]
                    print(f"    Parent SMILES: {smiles_preview}...")

    # SMILES对比分析
    if 'smiles' in df.columns and 'parent_smiles' in df.columns:
        salt_form_count = df[
            (df['smiles'].notna()) &
            (df['parent_smiles'].notna()) &
            (df['smiles'] != df['parent_smiles'])
        ].shape[0]
        print(f"\nSMILES分析:")
        print(f"  盐形式记录数（SMILES ≠ Parent SMILES）: {salt_form_count:,}")

def parse_args():
    """解析命令行参数"""
    parser = argparse.ArgumentParser(
        description='ChEMBL数据库查询工具 - 查询靶标活性数据（含parent molecule信息）',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
使用示例:
  # 通过UniProt AC查询
  %(prog)s -u P00533

  # 通过基因名搜索
  %(prog)s -g EGFR

  # 限制返回行数和活性类型
  %(prog)s -u P00533 -t IC50 Ki -m 10000

  # 指定输出文件
  %(prog)s -u P00533 -o egfr_activities.csv

  # 搜索靶标
  %(prog)s --search EGFR

  # 不使用分批查询
  %(prog)s -u P00533 --no-batch

  # 指定数据库路径
  %(prog)s -u P00533 -d /path/to/chembl.db

  # 查询特定分子的层级信息
  %(prog)s --molregno 12345 --hierarchy
        """
    )

    # 查询方式
    query_group = parser.add_mutually_exclusive_group()
    query_group.add_argument('-u', '--uniprotac',
                            help='UniProt Accession (例如: P00533)')
    query_group.add_argument('-g', '--gene',
                            help='基因名或靶标名 (例如: EGFR)')
    query_group.add_argument('--search',
                            help='搜索靶标 (支持模糊搜索)')

    # 可选参数
    parser.add_argument('-t', '--activity-types', nargs='+',
                       help='活性类型过滤 (例如: IC50 Ki Kd)')
    parser.add_argument('-m', '--max-rows', type=int, default=20000,
                       help='最大返回行数 (默认: 20000)')
    parser.add_argument('-b', '--batch-size', type=int, default=5000,
                       help='批次大小 (默认: 5000)')
    parser.add_argument('-o', '--output',
                       help='输出CSV文件路径')
    parser.add_argument('-d', '--db-path',
                       default='/home/xiaogaokeng/software/chembl/chembl_37/chembl_37_sqlite/chembl_37.db',
                       help='ChEMBL数据库路径')
    parser.add_argument('--organism',
                       help='物种过滤 (例如: "Homo sapiens")')
    parser.add_argument('--no-batch', action='store_true',
                       help='不使用分批查询 (适合小数据量)')
    parser.add_argument('--no-analyze', action='store_true',
                       help='不显示分析结果')
    parser.add_argument('--no-parent', action='store_true',
                       help='不包含parent molecule信息 (加快查询速度)')
    parser.add_argument('--molregno', type=int,
                       help='查询特定分子的层级信息')
    parser.add_argument('--hierarchy', action='store_true',
                       help='显示分子的完整层级关系')
    parser.add_argument('-v', '--verbose', action='store_true',
                       help='显示详细信息')

    return parser.parse_args()

def main():
    """主函数"""
    args = parse_args()

    # 检查数据库路径
    if not os.path.exists(args.db_path):
        print(f"错误: 数据库文件不存在: {args.db_path}")
        print("请使用 -d 参数指定正确的数据库路径")
        sys.exit(1)

    # 创建查询器
    querier = ChemblQueryOptimizer(args.db_path)

    try:
        print("连接数据库...")
        querier.connect()

        # 查询特定分子的层级信息
        if args.molregno:
            print(f"\n查询分子 molregno={args.molregno} 的层级信息...")

            if args.hierarchy:
                info = querier.get_molecule_hierarchy_info(args.molregno)
                if info:
                    print("\n分子层级关系:")
                    print(f"  Parent Molregno: {info['parent_molregno']}")
                    print(f"  Parent ChEMBL ID: {info['parent_chembl_id']}")
                    print(f"  Parent Name: {info['parent_pref_name']}")
                    if info['parent_smiles']:
                        print(f"  Parent SMILES: {info['parent_smiles'][:100]}...")
                    print(f"  Active Molregno: {info['active_molregno']}")
                    print(f"  Active ChEMBL ID: {info['active_chembl_id']}")
                    print(f"  Active Name: {info['active_pref_name']}")
                    if info['active_smiles']:
                        print(f"  Active SMILES: {info['active_smiles'][:100]}...")
                else:
                    print("未找到层级信息")
            else:
                info = querier.get_parent_molecule_info(args.molregno)
                if info:
                    print("\nParent Molecule信息:")
                    print(f"  Parent ChEMBL ID: {info['parent_chembl_id']}")
                    print(f"  Parent Name: {info['parent_pref_name']}")
                    print(f"  Parent Molregno: {info['parent_molregno']}")
                    if info['parent_smiles']:
                        print(f"  Parent SMILES: {info['parent_smiles'][:100]}...")
                    if info['parent_standard_inchi_key']:
                        print(f"  Parent InChI Key: {info['parent_standard_inchi_key']}")
                else:
                    print("未找到parent molecule信息（该分子可能本身就是parent）")

            return

        target_info = None

        # 搜索模式
        if args.search:
            print(f"\n搜索靶标: {args.search}")
            results = querier.search_targets(args.search, args.organism)

            if not results:
                print("未找到匹配的靶标")
                return

            print(f"\n找到 {len(results)} 个匹配的靶标:")
            print("-" * 80)
            for i, r in enumerate(results, 1):
                print(f"{i}. {r['pref_name']} ({r['chembl_id']})")
                print(f"   TID: {r['tid']} | 物种: {r['organism']}")
                if r['accession']:
                    print(f"   UniProt: {r['accession']}")
                if r['description']:
                    print(f"   描述: {r['description']}")
                print()

            # 如果只有一个结果，自动选择
            if len(results) == 1:
                target_info = results[0]
                print(f"自动选择唯一靶标: {target_info['pref_name']}")
            else:
                print("请使用 -u 或 -g 参数指定具体靶标")
                return

        # UniProt AC查询
        elif args.uniprotac:
            print(f"\n查询UniProt AC: {args.uniprotac}")
            target_info = querier.get_target_by_uniprot(args.uniprotac)

            if not target_info:
                print(f"未找到UniProt AC: {args.uniprotac}")
                print("尝试使用 --search 进行模糊搜索")
                return

        # 基因名查询
        elif args.gene:
            print(f"\n查询基因: {args.gene}")
            results = querier.get_target_by_gene(args.gene, args.organism)

            if not results:
                print(f"未找到基因: {args.gene}")
                return

            if len(results) == 1:
                target_info = results[0]
            else:
                print(f"\n找到 {len(results)} 个匹配的靶标:")
                for i, r in enumerate(results, 1):
                    print(f"{i}. {r['pref_name']} ({r['chembl_id']}) - {r['organism']}")

                # 默认选择第一个
                target_info = results[0]
                print(f"\n默认选择第一个: {target_info['pref_name']}")
        else:
            print("错误: 请指定查询参数 (-u, -g, --search, 或 --molregno)")
            print("使用 -h 查看帮助")
            return

        # 显示靶标信息
        print(f"\n✓ 靶标信息:")
        print(f"  名称: {target_info['pref_name']}")
        print(f"  ChEMBL ID: {target_info['chembl_id']}")
        print(f"  TID: {target_info['tid']}")
        print(f"  物种: {target_info['organism']}")
        if target_info.get('accession'):
            print(f"  UniProt: {target_info['accession']}")
        if target_info.get('description'):
            print(f"  描述: {target_info['description']}")

        # 查询活性数据
        print("\n" + "="*60)
        print("开始查询活性数据")
        if not args.no_parent:
            print("包含parent molecule信息")
        else:
            print("不包含parent molecule信息（快速模式）")
        print("="*60)

        if args.no_parent:
            # 使用原始查询（不含parent信息）
            # 需要临时修改查询方法
            original_batch = querier.get_activities_batch
            original_optimized = querier.get_activities_optimized

            def simple_batch(tid, batch_size=10000, max_rows=None):
                """简化版分批查询（不含parent信息）"""
                count_query = """
                SELECT COUNT(*)
                FROM activities act
                JOIN assays a ON act.assay_id = a.assay_id
                WHERE a.tid = ? AND act.standard_value IS NOT NULL
                """
                total_count = querier.conn.execute(count_query, (tid,)).fetchone()[0]
                print(f"总活性记录数: {total_count:,}")

                if max_rows and max_rows < total_count:
                    total_count = max_rows
                    print(f"限制返回: {max_rows:,} 条")

                query = """
                SELECT
                    md.chembl_id,
                    md.pref_name,
                    cs.canonical_smiles AS smiles,
                    cs.standard_inchi_key AS standard_inchi_key,
                    act.standard_type,
                    act.standard_relation,
                    act.standard_value,
                    act.standard_units,
                    act.pchembl_value,
                    a.assay_type,
                    a.description,
                    doc.pubmed_id
                FROM activities act
                JOIN assays a ON act.assay_id = a.assay_id
                JOIN molecule_dictionary md ON act.molregno = md.molregno
                LEFT JOIN compound_structures cs ON md.molregno = cs.molregno
                LEFT JOIN docs doc ON a.doc_id = doc.doc_id
                WHERE a.tid = ?
                    AND act.standard_value IS NOT NULL
                    AND act.standard_type IS NOT NULL
                ORDER BY act.standard_value ASC
                LIMIT ?
                """

                all_data = []
                offset = 0
                start_time = time.time()

                while offset < total_count:
                    current_batch = min(batch_size, total_count - offset)
                    batch_query = query + f" OFFSET {offset}"

                    try:
                        batch_start = time.time()
                        df_batch = pd.read_sql_query(
                            batch_query,
                            querier.conn,
                            params=(tid, current_batch)
                        )
                        all_data.append(df_batch)
                        batch_time = time.time() - batch_start
                        progress = min(100, (offset + current_batch) / total_count * 100)
                        print(f"进度: {progress:.1f}% | "
                              f"批次: {len(df_batch):,}条 | "
                              f"耗时: {batch_time:.2f}秒 | "
                              f"累计: {sum(len(d) for d in all_data):,}条")
                        offset += current_batch
                    except Exception as e:
                        print(f"批次获取失败 (offset={offset}): {e}")
                        break

                total_time = time.time() - start_time

                if all_data:
                    result_df = pd.concat(all_data, ignore_index=True)
                    print(f"\n✓ 数据获取完成！")
                    print(f"  总记录: {len(result_df):,}")
                    print(f"  总耗时: {total_time:.2f}秒")
                    return result_df
                else:
                    return pd.DataFrame()

            querier.get_activities_batch = simple_batch

        if args.no_batch:
            # 不使用分批查询
            df = querier.get_activities_optimized(
                target_info['tid'],
                activity_types=args.activity_types,
                max_rows=args.max_rows
            )
        else:
            # 使用分批查询
            df = querier.get_activities_batch(
                target_info['tid'],
                batch_size=args.batch_size,
                max_rows=args.max_rows
            )

        if df.empty:
            print("未找到活性数据")
            return

        # 分析数据
        if not args.no_analyze:
            analyze_activities(df, target_info)

        # 保存数据
        if args.output:
            output_file = args.output
        else:
            # 自动生成文件名
            target_name = target_info['pref_name'].replace(' ', '_').replace('/', '_')
            uniprot_suffix = f"_{target_info['accession']}" if target_info.get('accession') else ""
            timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            output_file = f"chembl_{target_name}{uniprot_suffix}_{timestamp}.csv"

        df.to_csv(output_file, index=False, encoding='utf-8-sig')
        print(f"\n✓ 数据已保存至: {output_file}")
        print(f"  文件大小: {os.path.getsize(output_file) / 1024 / 1024:.2f} MB")

        if args.verbose:
            print(f"\n数据列: {', '.join(df.columns.tolist())}")
            print(f"数据类型:\n{df.dtypes}")

            # 显示parent molecule统计
            if 'parent_chembl_id' in df.columns:
                print(f"\nParent Molecule统计:")
                print(f"  有parent的记录: {df['parent_chembl_id'].notna().sum():,}")
                print(f"  无parent的记录: {df['parent_chembl_id'].isna().sum():,}")
                if 'parent_smiles' in df.columns:
                    print(f"  有parent SMILES的记录: {df['parent_smiles'].notna().sum():,}")

    except KeyboardInterrupt:
        print("\n\n用户中断操作")
    except Exception as e:
        print(f"\n错误: {e}")
        if args.verbose:
            import traceback
            traceback.print_exc()
    finally:
        querier.close()
        print("\n数据库连接已关闭")

if __name__ == "__main__":
    main()
