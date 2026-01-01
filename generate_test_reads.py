import random
import argparse


def mutate_sequence(seq, error_rate=0.05):
    """配列にランダムなエラー（置換、挿入、欠失）を加える"""
    bases = ['A', 'T', 'G', 'C']
    result = []
    for base in seq:
        r = random.random()
        if r < error_rate * 0.5:  # 置換
            result.append(random.choice([b for b in bases if b != base]))
        elif r < error_rate * 0.75:  # 欠失
            pass  # 何も追加しない
        elif r < error_rate:  # 挿入
            result.append(base)
            result.append(random.choice(bases))
        else:
            result.append(base)
    return ''.join(result)


def write_fasta(filepath, name, seq, line_width=80):
    """FASTA形式で配列を出力する"""
    with open(filepath, 'w') as f:
        f.write(f">{name}\n")
        for i in range(0, len(seq), line_width):
            f.write(seq[i:i+line_width] + "\n")


def generate_test_reads(output_true, output_reads,
                        template_length=10000, num_reads=100,
                        error_rate=0.05, min_read_length=1000, seed=42):
    """
    テスト用のFASTAファイルを生成する。

    Args:
        output_true: 正解配列（true.fa）の出力パス
        output_reads: リードファイル（test_reads.fa）の出力パス
        template_length: テンプレート配列の長さ
        num_reads: 生成するリード数
        error_rate: エラー率（置換・挿入・欠失）
        min_read_length: 最小リード長
        seed: 乱数シード
    """
    random.seed(seed)
    bases = ['A', 'T', 'G', 'C']

    # 正解となるテンプレート配列を生成
    true_seq = ''.join(random.choices(bases, k=template_length))

    # true.faを出力
    write_fasta(output_true, f"true_sequence length={template_length}", true_seq)
    print(f"Generated {output_true}: true sequence ({template_length} bp)")

    # リードを生成（true_seqからノイズを加える）
    with open(output_reads, 'w') as f:
        for i in range(num_reads):
            # テンプレート全体から一様にstart, endをランダム選択
            while True:
                start = random.randint(0, template_length - 1)
                end = random.randint(0, template_length)
                if end - start >= min_read_length:
                    break
            subseq = true_seq[start:end]

            # エラーを加える
            mutated = mutate_sequence(subseq, error_rate=error_rate)

            f.write(f">read_{i:03d} start={start} end={end} length={len(mutated)}\n")
            for j in range(0, len(mutated), 80):
                f.write(mutated[j:j+80] + "\n")

    print(f"Generated {output_reads}: {num_reads} reads (error rate: {error_rate}, min_length: {min_read_length})")


def main():
    parser = argparse.ArgumentParser(
        description="Generate true sequence and test reads with errors"
    )
    parser.add_argument("output_true", help="Output FASTA file for true sequence")
    parser.add_argument("output_reads", help="Output FASTA file for reads")
    parser.add_argument("-l", "--length", type=int, default=10000,
                        help="True sequence length (default: 10000)")
    parser.add_argument("-n", "--num-reads", type=int, default=100,
                        help="Number of reads to generate (default: 100)")
    parser.add_argument("-e", "--error-rate", type=float, default=0.05,
                        help="Error rate for mutations (default: 0.05)")
    parser.add_argument("-m", "--min-read-length", type=int, default=1000,
                        help="Minimum read length (default: 1000)")
    parser.add_argument("-s", "--seed", type=int, default=42,
                        help="Random seed (default: 42)")

    args = parser.parse_args()

    generate_test_reads(
        args.output_true,
        args.output_reads,
        template_length=args.length,
        num_reads=args.num_reads,
        error_rate=args.error_rate,
        min_read_length=args.min_read_length,
        seed=args.seed
    )


if __name__ == "__main__":
    main()
