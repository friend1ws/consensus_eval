import subprocess
import tempfile
import logging
import os

logger = logging.getLogger(__name__)


def generate_consensus(input_fasta, output_file=None, tmp_dir=None,
                       start_margin=50, min_inclusion_ratio=0.9,
                       min_inclusion_count=3, min_consensus_length=1000,
                       num_polish_rounds=2):
    """
    FASTAファイルからconsensus配列を生成する。

    minimap2でall-vs-allアラインメントを行い、最も多くのリードを包含するリードを
    テンプレートとして選択し、raconで複数回ポリッシングを行う。

    Args:
        input_fasta: 入力FASTAファイルのパス
        output_file: 出力ファイルのパス（Noneの場合は標準出力）
        tmp_dir: 一時ファイル用ディレクトリ（Noneの場合は自動作成）
        start_margin: アラインメント開始位置のマージン
        min_inclusion_ratio: 包含と判定する最小比率
        min_inclusion_count: 最小包含カウント
        min_consensus_length: 最小consensus配列長
        num_polish_rounds: raconによるポリッシング回数

    Returns:
        consensus配列（失敗時はNone）
    """

    cleanup_tmp = tmp_dir is None
    if tmp_dir is None:
        tmp_dir = tempfile.mkdtemp()

    prefix = os.path.join(tmp_dir, "consensus")

    try:
        # Step 1: minimap2でall-vs-allアラインメント
        ava_paf = prefix + "_ava.paf"
        try:
            with open(ava_paf, 'w') as hout:
                subprocess.check_call(
                    ["minimap2", "-x", "ava-ont", input_fasta, input_fasta],
                    stderr=subprocess.DEVNULL, stdout=hout
                )
        except Exception as e:
            logger.warning(f'minimap2 ava-ont failed: {e}')
            return None

        # Step 2: inclusion countを計算
        readid2inclusion_count = {}
        with open(ava_paf, 'r') as hin:
            for line in hin:
                row = line.rstrip('\n').split('\t')
                # row[0]: query name, row[1]: query length, row[2]: query start, row[3]: query end
                # row[5]: target name, row[6]: target length, row[7]: target start, row[8]: target end

                # queryがtargetに包含されているか
                if int(row[2]) <= start_margin and \
                   (float(row[3]) - float(row[2])) / float(row[1]) >= min_inclusion_ratio:
                    if row[5] not in readid2inclusion_count:
                        readid2inclusion_count[row[5]] = 0
                    readid2inclusion_count[row[5]] += 1

                # targetがqueryに包含されているか
                if int(row[7]) <= start_margin and \
                   (float(row[8]) - float(row[7])) / float(row[6]) >= min_inclusion_ratio:
                    if row[0] not in readid2inclusion_count:
                        readid2inclusion_count[row[0]] = 0
                    readid2inclusion_count[row[0]] += 1

        if len(readid2inclusion_count) == 0:
            logger.debug("No inclusion relationships found")
            return None

        # Step 3: 最も多くのリードを包含するリードを選択
        readid_max = max(readid2inclusion_count, key=readid2inclusion_count.get)
        if readid2inclusion_count[readid_max] < min_inclusion_count:
            logger.debug(f"Max inclusion count {readid2inclusion_count[readid_max]} < {min_inclusion_count}")
            return None

        # Step 4: テンプレートリードを抽出
        ref_fa = prefix + "_ref.fa"
        with open(input_fasta, 'r') as hin, open(ref_fa, 'w') as hout:
            current_id = None
            current_seq = []
            found = False
            for line in hin:
                line = line.rstrip('\n')
                if line.startswith('>'):
                    if current_id == readid_max:
                        print(f">{current_id}\n{''.join(current_seq)}", file=hout)
                        found = True
                        break
                    current_id = line.lstrip('>').split()[0]
                    current_seq = []
                else:
                    current_seq.append(line)

            # 最後のシーケンスをチェック
            if not found and current_id == readid_max:
                print(f">{current_id}\n{''.join(current_seq)}", file=hout)
                found = True

        if not found:
            logger.warning(f"Template read {readid_max} not found in FASTA")
            return None

        # Step 5: raconで複数回ポリッシング
        current_ref = ref_fa
        consensus = None

        for round_num in range(1, num_polish_rounds + 1):
            # minimap2でマッピング
            ova_paf = f"{prefix}_ova_round{round_num}.paf"
            try:
                with open(ova_paf, 'w') as hout:
                    subprocess.check_call(
                        ["minimap2", "-x", "map-ont", current_ref, input_fasta],
                        stderr=subprocess.DEVNULL, stdout=hout
                    )
            except Exception as e:
                logger.warning(f'minimap2 map-ont failed at round {round_num}: {e}')
                return None

            # PAFレコード数をチェック
            paf_rec_count = sum(1 for _ in open(ova_paf, 'r'))
            if paf_rec_count < 3:
                logger.debug(f"Not enough PAF records ({paf_rec_count}) at round {round_num}")
                return None

            # raconでポリッシング
            polished_fa = f"{prefix}_polished_round{round_num}.fa"
            try:
                with open(polished_fa, 'w') as hout:
                    subprocess.check_call(
                        ["racon", input_fasta, ova_paf, current_ref],
                        stderr=subprocess.DEVNULL, stdout=hout
                    )
            except Exception as e:
                logger.warning(f'racon failed at round {round_num}: {e}')
                return None

            # ポリッシュされた配列を読み込み
            consensus = ""
            with open(polished_fa, 'r') as hin:
                for line in hin:
                    if not line.startswith('>'):
                        consensus += line.rstrip('\n')

            if len(consensus) < min_consensus_length:
                logger.debug(f"Consensus too short ({len(consensus)}) at round {round_num}")
                return None

            # 次のラウンド用にリファレンスを更新
            if round_num < num_polish_rounds:
                next_ref = f"{prefix}_ref_round{round_num + 1}.fa"
                with open(next_ref, 'w') as hout:
                    print(f">consensus_round{round_num}\n{consensus}", file=hout)
                current_ref = next_ref

        # 結果を出力
        if output_file:
            with open(output_file, 'w') as hout:
                print(f">consensus\n{consensus}", file=hout)

        return consensus

    finally:
        # 一時ディレクトリのクリーンアップ
        if cleanup_tmp and tmp_dir and os.path.exists(tmp_dir):
            import shutil
            shutil.rmtree(tmp_dir)


def main():
    import argparse

    parser = argparse.ArgumentParser(
        description="Generate consensus sequence from FASTA file using minimap2 and racon"
    )
    parser.add_argument("input_fasta", help="Input FASTA file")
    parser.add_argument("-o", "--output", help="Output file (default: stdout)")
    parser.add_argument("--tmp-dir", help="Temporary directory")
    parser.add_argument("--start-margin", type=int, default=50)
    parser.add_argument("--min-inclusion-ratio", type=float, default=0.9)
    parser.add_argument("--min-inclusion-count", type=int, default=3)
    parser.add_argument("--min-consensus-length", type=int, default=1000)
    parser.add_argument("--num-polish-rounds", type=int, default=2)

    args = parser.parse_args()

    logging.basicConfig(level=logging.DEBUG)

    consensus = generate_consensus(
        args.input_fasta,
        output_file=args.output,
        tmp_dir=args.tmp_dir,
        start_margin=args.start_margin,
        min_inclusion_ratio=args.min_inclusion_ratio,
        min_inclusion_count=args.min_inclusion_count,
        min_consensus_length=args.min_consensus_length,
        num_polish_rounds=args.num_polish_rounds
    )

    if consensus and not args.output:
        print(f">consensus\n{consensus}")


if __name__ == "__main__":
    main()
