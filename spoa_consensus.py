import argparse
import logging

import spoa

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
                       algorithm=0, m=5, n=-4, g=-8, e=-6, q=-10, c=-4):
    """
    pyspoaを使ってFASTAファイルからconsensus配列を生成する。

    Args:
        input_fasta: 入力FASTAファイルのパス
        output_file: 出力ファイルのパス（Noneの場合は標準出力に出力しない）
        algorithm: アラインメントアルゴリズム (0: local, 1: global, 2: semi-global)
        m: マッチスコア
        n: ミスマッチペナルティ
        g: ギャップ開始ペナルティ
        e: ギャップ伸長ペナルティ
        q: 2番目のギャップ開始ペナルティ
        c: 2番目のギャップ伸長ペナルティ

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

    # pyspoaでconsensusを生成
    try:
        consensus, msa = spoa.poa(sequences, algorithm=algorithm,
                                   m=m, n=n, g=g, e=e, q=q, c=c)
    except Exception as ex:
        logger.warning(f'pyspoa failed: {ex}')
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
        description="Generate consensus sequence from FASTA file using pyspoa"
    )
    parser.add_argument("input_fasta", help="Input FASTA file")
    parser.add_argument("-o", "--output", help="Output file (default: stdout)")
    parser.add_argument("-l", "--algorithm", type=int, default=0,
                        choices=[0, 1, 2],
                        help="Alignment algorithm: 0=local, 1=global, 2=semi-global (default: 0)")
    parser.add_argument("-m", "--match", type=int, default=5,
                        help="Match score (default: 5)")
    parser.add_argument("-n", "--mismatch", type=int, default=-4,
                        help="Mismatch penalty (default: -4)")
    parser.add_argument("-g", "--gap-open", type=int, default=-8,
                        help="Gap opening penalty (default: -8)")
    parser.add_argument("-e", "--gap-extend", type=int, default=-6,
                        help="Gap extension penalty (default: -6)")

    args = parser.parse_args()

    logging.basicConfig(level=logging.DEBUG)

    consensus = generate_consensus(
        args.input_fasta,
        output_file=args.output,
        algorithm=args.algorithm,
        m=args.match,
        n=args.mismatch,
        g=args.gap_open,
        e=args.gap_extend
    )

    if consensus and not args.output:
        print(f">consensus\n{consensus}")


if __name__ == "__main__":
    main()
