# 回路の再生成と公式再測定

以下はリポジトリの research/c44_fiber_dag から実行する。前提はPython、NumPy、SciPy、Lean 4.35.0。Native KickMixの再測定時には公式dfthcsos・FeMoCo FCIDUMP・固定シフトとKickMix 1.0.0を使用する。参照SHAと帰属は親ディレクトリのREFERENCE_SHA256.txt、NOTICEと各回路ZIPにある。

    python joint_entry/rebuild.py artifacts/input_precision_3225.zip artifacts/C44_joint_cache_head.zip /tmp/c44-entry-head
    python check_angles.py /tmp/c44-entry-head --lean lean
    python src/native_evaluate.py /tmp/c44-entry-head /tmp/c44-default.json
    python src/native_evaluate.py /tmp/c44-entry-head /tmp/c44-fresh.json --salt c44-joint-entry-gauge-20261205
    python check_archives.py artifacts --lean lean

rebuild.py はZIPから親KMB・選択された変更指示・係数を読み、回路を順番に生成する。生成した15本を測定済みバイナリとバイト単位で照合し、さらに独立のインタープリターで検査する。出力先は新規ディレクトリを指定する。物理再測定は角度をKMBから読み戻す。全候補のスコア判定はscoreboard.jsonにある。

REPRODUCE.md にキャッシュの探索と測定位相の修復手順がある。METHODSはこのjoint_entry、PREVIOUSはその親を指す。元の2,262候補、キャッシュ角度表、物理パルス、三箇所候補、一体下限をsearch_inputs.zipに格納した。係数回転の比較ではgauge_control.zipの元のW・H2_Iと直交行列を用いる。射影の精度は浮動小数点で評価し、保存した候補の再測定にはZIP内の係数を使う。
