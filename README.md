# Consensus Sequence Generation Tools

FASTAファイルからconsensus配列を生成するためのツール集。

## スクリプト一覧

| スクリプト | 手法 | 特徴 |
|-----------|------|------|
| `minimap2_racon.py` | minimap2 + racon | 高速、長い配列に強い |
| `abpoa_consensus.py` | pyabpoa (POA) | 中速、端が揃っていない場合はlocalモード推奨 |
| `spoa_consensus.py` | pyspoa (POA) | 低速、高カバレッジ |
| `generate_test_reads.py` | - | テストデータ生成用 |

## インストール

```bash
# 必須
pip install pyabpoa pyspoa

# 外部ツール（minimap2, racon）
brew install minimap2
brew install racon
# または conda install -c bioconda minimap2 racon
```

## 使い方

### 1. テストデータ生成

```bash
python generate_test_reads.py true.fa test_reads.fa -l 40000 -n 30 -m 5000

# オプション:
#   -l, --length         テンプレート配列長 (default: 10000)
#   -n, --num-reads      リード数 (default: 100)
#   -e, --error-rate     エラー率 (default: 0.05)
#   -m, --min-read-length 最小リード長 (default: 1000)
#   -s, --seed           乱数シード (default: 42)
```

### 2. minimap2 + racon

最も高速。長い配列（>10kb）に推奨。

```bash
python minimap2_racon.py test_reads.fa -o consensus.fa

# オプション:
#   --num-polish-rounds  ポリッシング回数 (default: 2)
#   --min-consensus-length 最小consensus長 (default: 1000)
```

### 3. abPOA

端が揃っていないリードには `-m l` (local) を推奨。

```bash
# Global alignment (端が揃っている場合)
python abpoa_consensus.py test_reads.fa -o consensus.fa -m g

# Local alignment (端が揃っていない場合)
python abpoa_consensus.py test_reads.fa -o consensus.fa -m l

# オプション:
#   -m, --mode           アラインメントモード: g=global, l=local, e=extension
#   --sort               リードを長さ順にソート
#   --max-reads N        使用する最大リード数
#   --match, --mismatch  スコアパラメータ
#   --gap-open1/2, --gap-ext1/2  ギャップペナルティ
#   --extra-b, --extra-f アダプティブバンディングパラメータ
```

### 4. SPOA

高カバレッジだが低速。

```bash
python spoa_consensus.py test_reads.fa -o consensus.fa

# オプション:
#   -l, --algorithm      0=local, 1=global, 2=semi-global (default: 0)
#   -m, --match          マッチスコア (default: 5)
#   -n, --mismatch       ミスマッチペナルティ (default: -4)
#   -g, --gap-open       ギャップ開始ペナルティ (default: -8)
#   -e, --gap-extend     ギャップ伸長ペナルティ (default: -6)
```

## ベンチマーク結果

40,000bp × 30リード（端が揃っていない）での比較:

| 手法 | Consensus長 | 精度 | 実行時間 |
|------|------------|------|----------|
| minimap2+racon | 38,701 bp | 100% | **0.9秒** |
| abPOA (global) | 33,661 bp | 100% | 38秒 |
| abPOA (local) | 39,255 bp | 100% | 75秒 |

## 推奨

- **長い配列 (>10kb)**: minimap2+racon
- **短い配列 (<10kb)**: abPOA または SPOA
- **端が揃っていない**: minimap2+racon または abPOA (local)
- **最高精度**: SPOA（ただし低速）

## 関連ツール

- **dorado polish**: ONT公式のポリッシングツール（実データ専用、basecallerメタデータ必要）
- **medaka**: ONT公式のニューラルネットワークベースのポリッシングツール
