import argparse
import logging

import pyabpoa

logger = logging.getLogger(__name__)


def read_fasta(filepath):
    """FASTAファイルから配列を読み込む"""
    sequences = []
    current_seq = []
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_seq:
                    sequences.append(''.join(current_seq))
                    current_seq = []
            else:
                current_seq.append(line)
        if current_seq:
            sequences.append(''.join(current_seq))
    return sequences


def generate_consensus(input_fasta, output_file=None,
                       align_mode='g', match=2, mismatch=4,
                       gap_open1=4, gap_open2=24,
                       gap_ext1=2, gap_ext2=1,
                       extra_b=10, extra_f=0.01,
                       sort_by_length=False, max_reads=None):
    """
    pyabpoaを使ってFASTAファイルからconsensus配列を生成する。

    Args:
        input_fasta: 入力FASTAファイルのパス
        output_file: 出力ファイルのパス（Noneの場合は標準出力に出力しない）
        align_mode: アラインメントモード ('g': global, 'l': local, 'e': extension)
        match: マッチスコア
        mismatch: ミスマッチペナルティ
        gap_open1: ギャップ開始ペナルティ1
        gap_open2: ギャップ開始ペナルティ2
        gap_ext1: ギャップ伸長ペナルティ1
        gap_ext2: ギャップ伸長ペナルティ2
        extra_b: アダプティブバンディングパラメータ（<0で無効化）
        extra_f: アダプティブバンディング係数（バンド幅 = extra_b + extra_f * L）
        sort_by_length: リードを長さ順にソート（長いものから）
        max_reads: 使用する最大リード数（Noneで全て使用）

    Returns:
        consensus配列（失敗時はNone）
    """
    # FASTAから配列を読み込み
    sequences = read_fasta(input_fasta)

    if not sequences:
        logger.warning('No sequences found in input file')
        return None

    if len(sequences) < 2:
        logger.warning('At least 2 sequences required for consensus')
        return sequences[0] if sequences else None

    # リードを長さ順にソート（長いものから）
    if sort_by_length:
        sequences = sorted(sequences, key=len, reverse=True)

    # 最大リード数を制限
    if max_reads and len(sequences) > max_reads:
        sequences = sequences[:max_reads]

    # pyabpoaでconsensusを生成
    try:
        aligner = pyabpoa.msa_aligner(
            aln_mode=align_mode,
            match=match,
            mismatch=mismatch,
            gap_open1=gap_open1,
            gap_open2=gap_open2,
            gap_ext1=gap_ext1,
            gap_ext2=gap_ext2,
            extra_b=extra_b,
            extra_f=extra_f
        )
        result = aligner.msa(sequences, out_cons=True, out_msa=False)
        consensus = result.cons_seq[0] if result.cons_seq else None
    except Exception as ex:
        logger.warning(f'pyabpoa failed: {ex}')
        return None

    if not consensus:
        logger.warning('No consensus generated')
        return None

    # ファイルに出力
    if output_file:
        with open(output_file, 'w') as f:
            f.write(f">consensus\n{consensus}\n")

    return consensus


def main():
    parser = argparse.ArgumentParser(
        description="Generate consensus sequence from FASTA file using pyabpoa"
    )
    parser.add_argument("input_fasta", help="Input FASTA file")
    parser.add_argument("-o", "--output", help="Output file (default: stdout)")
    parser.add_argument("-m", "--mode", default='g',
                        choices=['g', 'l', 'e'],
                        help="Alignment mode: g=global, l=local, e=extension (default: g)")
    parser.add_argument("--match", type=int, default=2,
                        help="Match score (default: 2)")
    parser.add_argument("--mismatch", type=int, default=4,
                        help="Mismatch penalty (default: 4)")
    parser.add_argument("--gap-open1", type=int, default=4,
                        help="Gap opening penalty 1 (default: 4)")
    parser.add_argument("--gap-open2", type=int, default=24,
                        help="Gap opening penalty 2 (default: 24)")
    parser.add_argument("--gap-ext1", type=int, default=2,
                        help="Gap extension penalty 1 (default: 2)")
    parser.add_argument("--gap-ext2", type=int, default=1,
                        help="Gap extension penalty 2 (default: 1)")
    parser.add_argument("--extra-b", type=int, default=10,
                        help="Adaptive banding parameter (default: 10, <0 to disable)")
    parser.add_argument("--extra-f", type=float, default=0.01,
                        help="Adaptive banding factor (default: 0.01)")
    parser.add_argument("--sort", action="store_true",
                        help="Sort reads by length (longest first)")
    parser.add_argument("--max-reads", type=int, default=None,
                        help="Maximum number of reads to use")

    args = parser.parse_args()

    logging.basicConfig(level=logging.DEBUG)

    consensus = generate_consensus(
        args.input_fasta,
        output_file=args.output,
        align_mode=args.mode,
        match=args.match,
        mismatch=args.mismatch,
        gap_open1=args.gap_open1,
        gap_open2=args.gap_open2,
        gap_ext1=args.gap_ext1,
        gap_ext2=args.gap_ext2,
        extra_b=args.extra_b,
        extra_f=args.extra_f,
        sort_by_length=args.sort,
        max_reads=args.max_reads
    )

    if consensus and not args.output:
        print(f">consensus\n{consensus}")


if __name__ == "__main__":
    main()
