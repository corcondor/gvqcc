# ANGLE27：ANGLE28の復元に必要なソース

元の回路は Syed Asad Ali。Apache-2.0 と帰属は[上位ディレクトリ](../README.md)の LICENSE.txt・NOTICE に従う。

ANGLE28の231・226を作るための前処理、基底生成、有限体消去、四部グラフによる位相再合成、係数パッチの適用コードをここに収録した。元Delta27の `restore.py` が私的な原票や既製の子KMBを要求していた部分は取り除いた。この公開版は、下記2アーカイブを**入力データ**として使い、コードはGitHub側から実行する。

    python angle27/prepare_angle28.py /path/to/GVQCC_Braid26_ANGLE15_private.zip /path/to/ANGLE27_Bank1_234_private_delta.tar.xz ./restored
    bash run.sh "$PWD/restored"
    python verify_digest.py Research3144

ANGLE27のtarから読み出すのは係数差分 `coeff/coeff.patch.xz` だけ。実KMBやNPZ、私的な原票はGitHubに載せていない。もう一方のZIPから親15本、NPZ、検証補助データを取得する。すべてローカルで実行。出力先は未作成のものを使う。

Bank 1・225 paid版の元コードと探索ログは、取得可能だったアーカイブとGitHubでは未確認。226版を225版と呼び替えていない。
