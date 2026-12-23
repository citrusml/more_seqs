# Dataset 1 Benchmark on NIGSC (Nextflow)

Dataset 1（パラログを含む root HOG, `<= 500` 配列）に対して5つの系統樹推定手法を並列実行し、さらに **PhyloPyPruner** による単一コピー化（Dataset 3 作成）に必要なペアファイル（`SPECIES@SEQID` ヘッダ付き MSA + 枝サポート値付きガイド系統樹）を同時に整備する Nextflow パイプラインです。

## ディレクトリ構成
- `main.nf`: Nextflow DSL2 ワークフロー本体
- `nextflow.config`: `standard`（ローカルテスト用）および `nigsc`（Grid Engine / SGE 用）プロファイル
- `bin/prepare_fasta.py`: ヘッダを PhyloPyPruner 互換の `SPECIES@SEQID` 形式へ整形し、`> max_seqs` をスキップ
- `bin/run_nj.py`: `MSA+NJ` および `PSA+NJ`（BLOSUM62, gap 10/1, Poisson / SSS linear, RapidNJ）
- `submit_nigsc.sh`: NIGSC 投入用 `qsub` スクリプト

## 実行手順

### 0. Dataset 1 の FASTA をスパコン上で一から取得する
`more_seqs/` 直下で以下を実行すると、OMA REST API からメタデータとアミノ酸配列を一括取得し、`data/ds1_euk_fasta/`（4,009件）・`data/ds1_bac_fasta/`（1,003件）を `>SPECIES@OMAID` 形式で生成します（キャッシュ対応・レジューム可）：
```bash
cd /path/to/more_seqs
python fetch_ds1_fastas.py --dataset euk --max-seqs 500 --workers 4
python fetch_ds1_fastas.py --dataset bac --max-seqs 500 --workers 4
```

### 1. NIGSC へのジョブ投入
```bash
chmod +x bin/prepare_fasta.py bin/run_nj.py submit_nigsc.sh
qsub submit_nigsc.sh /path/to/ds1_euk_fasta /path/to/results/ds1_euk_benchmark fasttree
```

### 2. PhyloPyPruner による Dataset 3 への変換（パイプライン完了後）
パイプラインの完了後、`${outdir}/ppp_input/` にペアの `.fa`（L-INS-i MSA）と `.tre`（FastTree または IQ-TREE2 の系統樹）が出力されます。
```bash
phylopypruner \
    --dir /path/to/results/ds1_euk_benchmark/ppp_input \
    --prune MI \
    --min-taxa 20 \
    --threads 8 \
    --output /path/to/results/ds3_euk_ppp
```
