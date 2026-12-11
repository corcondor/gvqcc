"""Audit the full-circuit score receipts and publish the reproducible comparison."""
import argparse
import base64
import hashlib
from io import BytesIO
import json
from math import isclose
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np

from publish_projection import BRANCH, HERE, REPO, ROOT, SOURCE, gh, publish


REFERENCE = HERE / "long-range-products-20261211-092739"
SALTS = (("default", ""), ("notebook", "notebook-verification"))
VERIFIER = "f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65"
NOTE = "DQI_SCORE_EXACT_CHECKS.md"
KMB = "GVQCC_900Q_4795d053.kmb.zst"


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rows(path):
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]


def triplets(ledger):
    return [(r["start"], int(r["sample_seed"]), int(r["measurement_seed"])) for r in ledger]


def seed_pairs(sha, salt):
    source = hashlib.sha256((sha + salt).encode()).hexdigest() if salt else sha
    rng = np.random.SeedSequence(int(source, 16), pool_size=8)
    blocks = rng.generate_state(3200, dtype=np.uint64).reshape(400, 2, 4)
    return [(256 * i, *(int.from_bytes(w.astype("<u8").tobytes(), "little") for w in pair))
            for i, pair in enumerate(blocks)]


def audited(run, sampling_sha=None):
    build = load(run / "build.json")
    assert build["width"] == 900 and build["instructions"] <= (1 << 28)
    reports = load(run / "official.json")
    for (label, salt), report in zip(SALTS, reports, strict=True):
        ledger = rows(run / f"{label}.jsonl")
        assert len(ledger) == 400 and report["shots"] == 102400
        assert report["sha256"] == report["circuit_sha256"] == build["sha256"]
        assert report["salt"] == salt and report["status"] == "PASS"
        assert report["width"] == 900 and report["num_ops"] == build["instructions"]
        assert report.get("sampling_sha256") == sampling_sha
        assert triplets(ledger) == seed_pairs(sampling_sha or build["sha256"], salt)
        assert all(sum(row[k] for row in ledger) == report[v] for k, v in
                   (("paid", "paid_total"), ("value", "value_errors"), ("phase", "phase_errors")))
        assert all(sum(row["counts"][gate] for row in ledger) == report["shot_operation_counts"][gate]
                   for gate in ("CCX", "CCZ", "CSWAP"))
        assert isclose(report["score"], report["repetition_factor"] * 900**2 * report["mean_paid"])
    return build, reports


def panel_paid(control, name):
    implementations = control["implementations"]
    ordinary = implementations[name]["rows"][:4]
    latest = implementations["recent"]["rows"][:4]
    assert len(ordinary) == 4 and all(not (r["value"] or r["phase"] or r["mask"] or r["ancilla"]) for r in ordinary)
    for a, b in zip(ordinary, latest, strict=True):
        assert all(a[k] == b[k] for k in ("sample_seed", "measurement_seed", "input_sha256"))
    return sum(r["paid"] for r in ordinary) / 1024


def local_portfolio(portfolio, reports):
    old = {r["salt"]: r for r in portfolio["official_v2_dqi"]}
    return [portfolio["local_combined_scores"][r["salt"]]["fusion"] *
            (old[r["salt"]]["official_dqi_cost"] / r["score"]) ** (1 / 3) for r in reports]


def pair_report(run, prior, paired):
    result = []
    for (label, salt), before, after in zip(SALTS, prior, paired, strict=True):
        old = rows(REFERENCE / f"{label}.jsonl")
        new = rows(run / "common-b484-salts" / f"{label}.jsonl")
        assert triplets(old) == triplets(new)
        result.append(dict(salt=salt, matched_batches=len(new), shots=after["shots"],
                           paid_delta=after["mean_paid"] - before["mean_paid"],
                           value_errors_before=before["value_errors"], value_errors_after=after["value_errors"],
                           phase_errors_before=before["phase_errors"], phase_errors_after=after["phase_errors"],
                           cost_before=before["score"], cost_after=after["score"],
                           cost_change_pct=100 * (after["score"] / before["score"] - 1)))
    return result


def add_receipts(files, root, names):
    for name in names:
        for p in (root / name).iterdir():
            if p.suffix in (".json", ".jsonl"):
                relative = p.relative_to(root).as_posix()
                files[f"receipts/score-exact/{relative}"] = p.read_bytes()


def make_document(run, prior, candidates, pair, portfolio, own_portfolio, artifact):
    content = [(HERE / "DQI_SCORE_EXACT_THEORY_JA.md").read_text(encoding="utf-8"),
               "## 候補のSHAを使った公式実行", "",
               "各saltは102,400件です。復元誤りは症候の不一致または補助線の残留です。位相誤りは復元に成功した入力で数えます。採点費用は反復係数と量子幅の二乗、平均実行paidの積で、小さいほど高いスコアになります。比較した新しい全KMBは900Qで、研究で適用する268,435,456命令の上限に収まりました。 [検証器](source/base/work/guarded-uncompute/prior/verify_submission_dqi.py)", "",
               "| 回路 | 命令数 | salt | 平均paid | 復元誤り | 位相誤り | 採点費用 |",
               "| --- | ---: | --- | ---: | ---: | ---: | ---: |"]
    for build, reports in [prior, *candidates]:
        for (_, salt), report in zip(SALTS, reports, strict=True):
            content.append(f'| `{build["sha256"][:8]}` | {build["instructions"]:,} | {salt or "既定"} | '
                           f'{report["mean_paid"]:,.5f} | {report["value_errors"]} | {report["phase_errors"]} | '
                           f'{report["score"]:,.2f} |')
    content += ["", "[新候補の原票](receipts/score-exact/) · [前回の `b4841daf` の原票](receipts/long-range-products-b4841daf/)", "",
                "## 同一の公式入力と初期測定seedでの対照", "",
                "`b4841daf` のSHAが決める既定・Notebook各400バッチで、両回路に同じサンプルseedと初期測定seedを与えました。全800バッチで両seedを照合しました。`4795d053` は6箇所の位相判定を戻し、19ビットの別判定と恒等・逆数の座標を使います。下表は固定入力の比較です。", "",
                "| salt | 件数 | `4795d053` の平均paid差 | 復元誤りの前後 | 位相誤りの前後 | 採点費用差 |",
                "| --- | ---: | ---: | --- | --- | ---: |"]
    for r in pair:
        content.append(f'| {r["salt"] or "既定"} | {r["shots"]:,} | {r["paid_delta"]:+.5f} | '
                       f'{r["value_errors_before"]} → {r["value_errors_after"]} | '
                       f'{r["phase_errors_before"]} → {r["phase_errors_after"]} | {r["cost_change_pct"]:+.6f}% |')
    ordinary = load(run / "counterfactuals.json")
    exact_delta = panel_paid(ordinary, "full_test") - panel_paid(ordinary, "base_exact")
    content += ["", f"別の通常1,024件で、全幅の6判定と25ビット判定を使う `a2e4bb40` は、同じ全幅判定を使う親 `7c92559a` より平均 {abs(exact_delta):.5f} paid低く、復元・位相の誤りは0件でした。過去の通常分布で生じた誤りも、実行時のseedを保持して確認しました。 [固定入力の原票](receipts/score-exact/common-b484-salts/) · [通常回帰と過去の誤り](receipts/score-exact/counterfactuals.json)", "",
                "## 復元誤りと合成スコア", "",
                "`a2e4bb40` のNotebookで出た復元誤り3件を同じseedで再生すると、3件とも親 `7c92559a` に再現しました。うち2件は889Qの旧復号モデルで第17段のピボットが0になりました。恒等・逆数・64乗・平方根の4座標で同じモデル上の停止を確認しました。これは旧モデルによる診断です。900Qの物理回路上で当該命令の修正は実施していません。 [旧モデルの診断原票](receipts/score-exact/crt-model-failures.json)", ""]
    observed = load(run / "own-sha-residuals.json")["witnesses"]
    assert len(observed) == 3 and sum(r["agrees_with_full_flag"] for r in observed) == 2
    assert all(r["quadratic_irreducible"] and r["quadratic"][1] == 2089 for r in observed)
    content += [r"`4795d053` 自身の公式実行で残った復元誤りも、同じ入力・初期測定seedで全3件を再現しました。別判定を25ビットに戻すと既定の1件が解消し、残り2件は親回路にも同じ症候差分で再現しました。3件とも、差分症候の最小漸化式の特性多項式は \(\mathrm{GF}(4096)\) 上の既約二次式の平方です。3個の二次式の1次係数は同じで、定数項は異なります。 [全回路の再実行と差分症候](receipts/score-exact/own-sha-residuals.json)", "",
                "化学と逆平方根の採点費用を `v2 fusion` の実測値で固定し、DQIだけを `4795d053` の公式費用に置き換えて合成スコアを再計算しました。提出物全体の再採点は行っていません。", "",
                "| salt | `v2 fusion` の合成スコア | `4795d053` の公式DQI費用で再計算 | 差 |",
                "| --- | ---: | ---: | ---: |"]
    for (_, salt), score in zip(SALTS, own_portfolio, strict=True):
        old = portfolio["local_combined_scores"][salt]["fusion"]
        content.append(f"| {salt or '既定'} | {old:.10f} | {score:.10f} | {score-old:+.10f} |")
    content += ["", "[合成費用の出典](receipts/score-exact/v2-comparison.json)", "",
                "## 全KMBの再構築", "",
                f"`{KMB}` の非圧縮SHA-256は `{artifact['sha256']}` です。圧縮SHA-256は `{artifact['compressed_sha256']}` です。展開後は {artifact['bytes']:,} バイトです。 [展開後の検査原票](receipts/score-exact/verified-kmb.json)", "",
                "`7c92559a` の全KMBと差分ZIPを用意し、ZIPにある `apply_delta.py` を実行します。親と出力の非圧縮SHA-256を照合します。", "",
                "```powershell",
                "python apply_delta.py GVQCC_900Q_7c92559a.kmb.zst GVQCC_900Q_4795d053_signed_delta.zip GVQCC_900Q_4795d053.kmb.zst",
                "```", "",
                "[差分ZIP](deltas/GVQCC_900Q_4795d053_signed_delta.zip) · [全幅版 `a2e4bb40` の差分](deltas/GVQCC_900Q_a2e4bb40_exact_delta.zip) · [親と検証環境の再現手順](REPRODUCE.md)", "",
                "座標を変更した版は `score_square_root_chart.py` で再生成できます。`source/` で、親KMBと既存の19ビット判定差分を `outputs/` に置きます。下記の `$exact` は `build.json` と `GVQCC_900Q_a2e4bb40_exact_delta.zip` を置いた作業ディレクトリです。`--checked-official` に替えると候補自身のSHAで公式検証を実行します。", "",
                "```powershell",
                f"$rotation = '{candidates[2][0]['sha256']}'",
                "python work/fda-paid/score_square_root_chart.py base $exact recheck --wider --full-flag --sort-source work/fda-paid/score-sort-layout.zip --emit rotation-137-rotation-777 --expected-sha $rotation --kmb rotation-900Q.kmb.zst",
                "```", "",
                "[全回路生成・検証ソース](source/work/fda-paid/) · [新候補の生の公式バッチ](receipts/score-exact/)", ""]
    return "\n".join(content)


def prepare(run):
    prior = audited(REFERENCE)
    names = ("square-root-charts", "wide-exact-charts", "exact-signed-official")
    candidates = [audited(run), *(audited(run / name) for name in names)]
    _, paired = audited(run / "common-b484-salts", prior[0]["sha256"])
    comparison = pair_report(run, prior[1], paired)
    artifact = load(run / "verified-kmb.json")
    assert artifact["sha256"] == candidates[-1][0]["sha256"]
    with (ROOT / "outputs" / KMB).open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == artifact["compressed_sha256"]
    portfolio = load(ROOT / "outputs/GVQCC_highscore_v2_fusion.json")
    own_portfolio = local_portfolio(portfolio, candidates[-1][1])
    note = make_document(run, prior, candidates, comparison, portfolio, own_portfolio, artifact)
    files = {NOTE: note.encode()}
    add_receipts(files, run, (".", *names, "common-b484-salts"))
    files["receipts/score-exact/comparison.json"] = (json.dumps(dict(
        paired=comparison, own_sha_portfolio=own_portfolio, verifier_sha256=VERIFIER), indent=2) + "\n").encode()
    files["receipts/score-exact/v2-comparison.json"] = (json.dumps({k: portfolio[k] for k in
        ("official_v2_dqi", "local_combined_scores")}, indent=2) + "\n").encode()
    for delta in sorted(run.glob("GVQCC_900Q_*_delta.zip")):
        with ZipFile(delta) as archive:
            pin = json.loads(archive.read("manifest.json"))["sha256"]
            assert not archive.testzip() and pin in {b["sha256"] for b, _ in candidates}
        files[f"deltas/{delta.name}"] = delta.read_bytes()
    for filename in ("score_exact_predicates.py", "score_error_controls.py", "score_square_root_chart.py",
                     "score_crt_failure_diagnosis.py", "score_replay_residual.py", "compose_signed_delta.py",
                     "publish_score_exact.py"):
        files[f"source/work/fda-paid/{filename}"] = (HERE / filename).read_bytes()
    files["source/work/fda-paid/compact659-selected/two.log"] = (HERE / "compact659-selected/two.log").read_bytes()
    files["source/work/dqi-315072/replay_full.py"] = (ROOT / "work/dqi-315072/replay_full.py").read_bytes()
    files["source/base/work/fixed315/compact_charts.py"] = (SOURCE / "work/fixed315/compact_charts.py").read_bytes()
    files["source/base/work/fixed315/full-degree/full_delta.zip"] = (SOURCE / "work/fixed315/full-degree/full_delta.zip").read_bytes()
    sort_path = ROOT / "outputs/GVQCC_900Q_power_conjugate_source_and_receipts.zip"
    compact_layout = BytesIO()
    with ZipFile(sort_path) as original, ZipFile(compact_layout, "w", ZIP_DEFLATED) as repackage:
        repackage.writestr("sorts.tsv", original.read("sorts.tsv"))
    files["source/work/fda-paid/score-sort-layout.zip"] = compact_layout.getvalue()
    return files, candidates[-1][1], own_portfolio


def remote_text(path, commit):
    entry = gh(f"contents/{path}?ref={commit}")
    return base64.b64decode(entry["content"]).decode()


def record(run, no_publish):
    files, official, portfolio = prepare(run)
    details = dict(sha256=official[0]["sha256"], own_sha_portfolio=portfolio,
                   official=[{k: r[k] for k in ("salt", "mean_paid", "score", "value_errors", "phase_errors")}
                             for r in official])
    target = ROOT / "outputs/GVQCC_900Q_exact_phase_score_report.md"
    target.write_bytes(files[NOTE])
    if not no_publish:
        parent = gh("git/ref/heads/" + BRANCH)["object"]["sha"]
        new_entry = ("`4795d053` の全900Qで位相判定6箇所を復元しました。"
                     "同一の通常分布204,800件で前回の位相誤り2件が消え、採点費用は両saltで約0.45%減りました。"
                     "候補自身のSHAを使う公式値、全KMBの差分、有限体座標変換の導出を記録しました。")
        readme = remote_text(f"{BRANCH}/README.md", parent)
        first, tail = readme.split("\n", 1)
        files["README.md"] = (f"{first}\n\n{new_entry} [{NOTE}]({NOTE})\n" + tail).encode()
        agents = remote_text("AGENTS.md", parent)
        marker = "### 900Q比較研究 — 測定対象移送の復元修正"
        if marker not in agents:
            raise ValueError("Cannot locate the beginning of the research record")
        latest = f"### 900Q比較研究 — 位相判定6箇所の全幅化\n\n{new_entry} [全回路の測定と数学]({BRANCH}/{NOTE})\n\n"
        updates = {"AGENTS.md": agents.replace(marker, latest + marker, 1).encode()}
        details.update(publish(files, "Measure exact phase checks on full 900Q DQI circuits", parent, updates))
        details["url"] = f"https://github.com/{REPO}/blob/{details['commit']}/{BRANCH}/{NOTE}"
    print(json.dumps(details, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--no-publish", action="store_true")
    args = parser.parse_args()
    record(args.run, args.no_publish)
