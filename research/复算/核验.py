"""用标准库核对交付清单，可另外比较一个独立复算的结果目录。仅执行读取。"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
HOME = HERE.parent
LEDGER = HOME / '完整性清单.sha256'


def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--compare', type=Path, help='与交付数据逐字节比较的目录')
    opt = args.parse_args()
    problems = []
    files = {}
    for s in LEDGER.read_text(encoding='utf8').splitlines():
        key, name = s.split('  ', 1)
        file = (HOME/name).resolve()
        if not file.is_relative_to(HOME) or name in files or len(key) != 64:
            raise ValueError('清单路径或格式有误 ' + name)
        files[name] = key
        if not file.is_file() or digest(file) != key:
            problems.append('缺失或有改动  '+name)
    print('已核对清单列出的文件数',len(files))
    counts = json.loads((HERE/'结果/summary.json').read_text(encoding='utf8'))['csv_rows']
    for stem, count in counts.items():
        path = HERE/'结果'/(stem+'.csv')
        with path.open(encoding='utf-8-sig',newline='') as handle:
            rows = csv.reader(handle)
            next(rows)
            if sum(1 for _ in rows) != count:
                problems.append('数据行数不符  '+path.name)
    print('数据表数',len(counts),'  预期不含表头的数据行数',sum(counts.values()))
    if opt.compare is not None:
        other = opt.compare.resolve()
        if other == HERE/'结果':
            raise ValueError('请选择独立复算目录')
        baseline = {Path(k).name:h for k,h in files.items() if k.startswith('复算/结果/')}
        if len(baseline) != len(counts)+1:
            raise ValueError('清单缺少计算表或摘要')
        different = []
        for name, expected in baseline.items():
            new = other/name
            if not new.is_file() or digest(new) != expected:
                different.append(name)
        print('独立复算中逐字节一致的文件数',len(baseline)-len(different),'/',len(baseline))
        for name in different:
            problems.append('独立结果缺失或字节不同  '+name)
    if problems:
        for desc in problems:
            print(desc, file=sys.stderr)
        print('不同的数值库、处理器或浮点运算路径可能引起末位差异。请对照复算说明检查。',file=sys.stderr)
        return 1
    print('核验通过。文件一致性不能替代物理检验。')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
