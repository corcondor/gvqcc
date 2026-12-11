"""Check the complete-circuit calibration, measurements, and artifact, then publish."""

import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

from full_residue_phase import HERE, ROOT
from publish_projection import BRANCH, REPO, gh, publish
from publish_score_exact import audited, load, local_portfolio, remote_text


NOTE = "WRONSKIAN_FULL_RESIDUE.md"
KMB = "GVQCC_900Q_wronskian_residue_full.kmb.zst"
PREFIX = "receipts/wronskian-full"
OLD = HERE / "score-exact-predicates-20261211-105936/exact-signed-official"


def markdown(build, reference, paired, holdout, stock, official, scores, artifact, replay):
    text = [
        "# ロンスキアンの平方根留数を接続した900Q全回路", "",
        f"`{build['sha256'][:8]}` に、元の70症候と公開マスクから位相付与と症候復元までを行う全DQIを実装しました。",
        f"900Q、{build['instructions']:,}命令です。{build['phase_sites']:,}か所の位相処理を平方根留数で実行します。",
        "既存の復号器が回路内で求めた振幅を再利用します。公開マスク側の双対変換もKMB内で計算します。",
        "[生成器](source/work/wronskian_phase/full_residue_phase.py) · [回路の原票](receipts/wronskian-full/build.json)", "",
        "## ロンスキアンと位相の対応", "",
        r"有限体を \(K=\mathrm{GF}(4096)\) とします。ロケータ \(D\) と、規格化された振幅 \(e_a\) に対応する分子 \(N\) を使います。\(a\) が有効な単根であれば、\(e_a=N(a)/D'(a)\) です。\(W=\sqrt{(DN)'}\) なので、根では \(W(a)^2=D'(a)N(a)\) です。標数2の平方写像が単射であることから次が成り立ちます。", "",
        r"\[ \frac{W(a)}{D'(a)}=\sqrt{\frac{N(a)}{D'(a)}}=\sqrt{e_a}. \]", "",
        r"既存復号器が評価点ごとに生成する量子ビット列を \(v=B_a e_a\) とします。\(B_a\) は物理線が使う12ビットの座標変換です。\(M_a=\sqrt{\;\cdot\;}\circ B_a^{-1}\) を量子線に適用すると、その量子線に \(\sqrt{e_a}\) が現れます。元の位相ビットが \(m_a^\mathsf{T}v\) なら、公開側のビットを \(M_a^{-\mathsf{T}}m_a\) へ変換すると同じ位相になります。量子側と公開側の変換は制御NOTと交換で生成しました。位相付与後に量子線を元の座標へ戻します。既存のロケータの零判定とその測定回数を維持します。", "",
        "係数多項式としてのロンスキアンは展開しません。既存の規格化処理が法多項式上の振幅を求めるため、各点で平方根留数を直接利用できます。規格化そのものとロケータの零判定が引き続き有料です。従って、公開係数を外から渡す旧部品の0 paidを全回路には適用できません。 [局所恒等式のLean証明](source/work/wronskian_phase/WronskianPhase.lean) · [旧部品の検証範囲](WRONSKIAN_PHASE.md) · [可逆復号の先行研究、Khattar et al.](https://arxiv.org/abs/2510.10967v2)", "",
        "## 基底の同定と全回路の実測", "",
        f"通常分布の8,192件で各物理区間の12次元の基底を同定しました。別の通常入力{holdout['shots']:,}件では、{holdout['examined_roots']:,}件の有効な根を実際の回路から読み出しました。4,026か所すべてを含み、振幅の不一致は0件でした。基底はゲート列を作るための定数です。回路の実行時には未知の誤り位置・振幅も測定seedも外部から与えません。 [基底を確認するコード](source/work/wronskian_phase/calibrate_residue_basis.py) · [独立入力の原票](receipts/wronskian-full/residue-basis-holdout.json)", "",
        f"`{reference['sha256'][:8]}` と同じ通常1,024件で、全量子線・公開マスク・生の位相の不一致は0件でした。以前の公式復元誤りを含む768件も同じ条件で再生し、両回路の出力が一致しました。通常1,024件の平均paidは両方とも{sum(r['paid'] for r in paired['candidate'][:4])/1024:,.5f}でした。",
        f"最初の256件を実行融合なしのNativeで比較し、CCX、CCZ、CSWAP、HMRがすべて一致しました。平均HMRは{stock['candidate']['counts']['HMR']/stock['shots']:,.5f}回です。 [通常回帰](receipts/wronskian-full/paired.json) · [実行融合を外した照合](receipts/wronskian-full/unfused-paired.json)", "",
        "## 候補自身のSHAでの採点", "",
        "各saltの件数は102,400です。位相誤りは復元に成功した入力で数えます。採点費用は小さいほどスコアが高くなります。最後の列は化学と逆平方根の費用を `v2 fusion` の実測値に固定した合成値です。 [採点原票](receipts/wronskian-full/official.json)", "",
        "| salt | 平均paid | 復元誤り | 位相誤り | DQIの採点費用 | 合成スコアの再計算 |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row, score in zip(official, scores, strict=True):
        text.append(f"| {row['salt'] or '既定'} | {row['mean_paid']:,.5f} | {row['value_errors']} | "
                    f"{row['phase_errors']} | {row['score']:,.2f} | {score:.8f} |")
    text += ["", "固定入力でのpaidの削減は0です。回路のSHAが変わると公式の入力と初期測定seedも変わるため、公式表の差には入力集合の違いが入ります。", "",
             f"候補の公式実行で出た復元誤り{replay['restoration_errors']}件を同じ入力と初期測定seedで親回路に与え、全件で同一の不一致を再現しました。 [公式誤りの対照原票](receipts/wronskian-full/official-failures-paired.json)", "",
             "## 同じ全KMBの再構築", "",
             (f"非圧縮SHA-256は `{build['sha256']}` です。"
              f"圧縮SHA-256は `{artifact['compressed_sha256']}`、圧縮後のサイズは{artifact['stored_bytes']:,}バイトです。"
              " [展開照合の原票](receipts/wronskian-full/verified-kmb.json)"), "",
             "差分ZIPの `apply_delta.py` に、親 `7c92559a` のKMB、差分ZIP、復元先の順で渡すと、親と結果のSHA-256を照合します。", "",
             "```powershell",
             f"python apply_delta.py GVQCC_900Q_7c92559a.kmb.zst GVQCC_900Q_{build['sha256'][:8]}_wronskian_residue_delta.zip {KMB}",
             "```", "",
             "生成器から再構築する場合は `source/` に移動します。`$parent` は `7c92559a` の圧縮KMB、`base` は検証器を含む作業ディレクトリです。", "",
             "```powershell",
             "python work/wronskian_phase/full_residue_phase.py base ../deltas/GVQCC_900Q_4795d053_signed_delta.zip rerun --parent $parent --encoded-bases ../receipts/wronskian-full/residue-bases.json --reference-receipts ../receipts/score-exact --official",
             "```", "",
             f"[全KMBの差分](deltas/GVQCC_900Q_{build['sha256'][:8]}_wronskian_residue_delta.zip) · [親回路と環境の再現手順](REPRODUCE.md)", ""]
    return "\n".join(text)


def record(args):
    run, probes = args.run, args.probes
    build, official = audited(run)
    previous, _ = audited(OLD)
    assert build["phase_sites"] == 4026 and build["measured_residue_basis"]
    assert build["comparison_sha256"] == previous["sha256"] and build["static_paid"] == previous["static_paid"]
    artifact = load(run / "verified-kmb.json")
    assert artifact["sha256"] == build["sha256"] and artifact["instructions"] == build["instructions"]
    with (ROOT / "outputs" / KMB).open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == artifact["compressed_sha256"]
    paired = load(run / "paired.json")
    for a, b in zip(paired["reference"], paired["candidate"], strict=True):
        assert all(a[k] == b[k] for k in ("input_sha256", "measurement_seed", "quantum_sha256",
                                         "mask", "raw_phase_bits", "paid", "counts"))
    assert paired["panels"] == 7 and all(sum(b[k] for b in paired["candidate"][:4]) == 0
                                         for k in ("value", "phase", "mask", "ancilla"))
    holdout = load(probes / "residue-basis-holdout.json")
    basis = load(probes / "residue-bases.json")
    assert holdout["mismatches"] == 0 and holdout["covered_sites"] == len(basis["cells"]) == 4026
    assert not set(basis["sample_seeds"]) & set(holdout["sample_seeds"])
    stock = load(run / "unfused-paired.json")
    for key in ("CCX", "CCZ", "CSWAP", "HMR"):
        assert stock["parent"]["counts"][key] == stock["candidate"]["counts"][key]
    delta = run / f"GVQCC_900Q_{build['sha256'][:8]}_wronskian_residue_delta.zip"
    with ZipFile(delta) as archive:
        manifest = json.loads(archive.read("manifest.json"))
        assert not archive.testzip() and manifest["sha256"] == build["sha256"]
    replay = load(run / "official-failures-paired.json")
    assert replay["sha256"] == build["sha256"] and replay["parent_sha256"] == previous["sha256"]
    assert replay["restoration_errors"] == sum(row["value_errors"] for row in official)
    scores = local_portfolio(load(ROOT / "outputs/GVQCC_highscore_v2_fusion.json"), official)
    note = markdown(build, previous, paired, holdout, stock, official, scores, artifact, replay)
    (ROOT / "outputs/GVQCC_900Q_wronskian_residue_full_report.md").write_text(note, encoding="utf-8")
    files = {NOTE: note.encode(), f"deltas/{delta.name}": delta.read_bytes()}
    files.update({f"{PREFIX}/{p.name}": p.read_bytes() for p in run.iterdir() if p.suffix in (".json", ".jsonl", ".log")})
    files.update({f"{PREFIX}/{p}": (probes / p).read_bytes()
                  for p in ("residue-basis-holdout.json", "live-residue.json")})
    files[f"{PREFIX}/residue-bases.json"] = (json.dumps(basis, separators=(",", ":")) + "\n").encode()
    for p in ("full_residue_phase.py", "check_live_residue.py", "calibrate_residue_basis.py", "compare_full_residue_failures.py",
              "WronskianPhase.lean", "publish_full_residue.py"):
        files[f"source/work/wronskian_phase/{p}"] = (Path(__file__).resolve().parent / p).read_bytes()
    grid = "work/norm900/baseline-phase-cells.tsv"
    files[f"source/{grid}"] = (ROOT / grid).read_bytes()
    details = dict(sha256=build["sha256"], portfolio=scores, official=official)
    if not args.local_only:
        head = gh("git/ref/heads/" + BRANCH)["object"]["sha"]
        for name in ("README.md", "WRONSKIAN_PHASE.md"):
            title, rest = remote_text(f"{BRANCH}/{name}", head).split("\n", 1)
            preamble = f"900Qの全回路 `cb13a9ca` に平方根留数の位相処理を接続しました。 [全KMBの測定と再現]({NOTE})"
            files[name] = (title + "\n\n" + preamble + "\n" + rest).encode()
        agents = remote_text("AGENTS.md", head)
        marker = "### 900Q比較研究 — 位相判定6箇所の全幅化"
        if marker not in agents:
            raise ValueError("Cannot locate the existing research record")
        entry = (f"### 900Q比較研究 — ロンスキアン平方根留数の全回路への接続\n\n"
                 f"`{build['sha256'][:8]}` は900Qの全KMBです。同一入力と測定seedの1,792件で位相・量子出力・paidが親と一致しました。"
                 f"候補自身の公式両saltと4,026区間の有限体基底の照合を記録しました。 [測定と再現]({BRANCH}/{NOTE})\n\n")
        details.update(publish(files, "Connect square-root Wronskian residues through the full DQI circuit", head,
                               {"AGENTS.md": agents.replace(marker, entry + marker, 1).encode()}))
        details["url"] = f"https://github.com/{REPO}/blob/{details['commit']}/{BRANCH}/{NOTE}"
    print(json.dumps(details, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("probes", type=Path)
    parser.add_argument("--local-only", action="store_true")
    record(parser.parse_args())
