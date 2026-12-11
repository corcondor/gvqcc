"""Audit, package and publish the measurements from the 900Q locator branch."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from zipfile import ZIP_DEFLATED, ZipFile

import zstandard

from record_polynomial_karatsuba import BASE, ROOT, json_read, official_receipts


HERE = Path(__file__).resolve().parent
WORK = HERE/"locator-weight-full"
RUN = WORK/"all"
NOTE = "LOCATOR_WEIGHT_CRT.md"
LABEL = "receipts/coherent-locator-weight"
SOURCE = "source/work/wronskian_phase"


def operation_mean(rows, name):
    return sum(row["counts"][name] for row in rows)/1024


def full_digest(path):
    with path.open("rb") as source:
        with zstandard.ZstdDecompressor(max_window_size=1<<30).stream_reader(source) as raw:
            return hashlib.file_digest(raw,"sha256").hexdigest()


def checked(lean):
    from residues import sqrt

    build,pair = [json_read(RUN/f"{name}.json") for name in ("build","paired")]
    sha, base = build["sha256"],build["parent_sha256"]
    if build["width"]!=900 or build["instructions"]>1<<28 or pair["sha256"]!=sha or pair["shots"]!=1024:
        raise ValueError("The recorded circuit or regression manifest does not match")
    keys = ("input_sha256","measurement_seed","quantum_sha256","raw_phase_bits","value_bits","mask")
    for a,b in zip(pair["parent"],pair["candidate"],strict=True):
        if any(a[k]!=b[k] for k in keys):
            raise ValueError("The matched circuits did not produce the same state")
    if pair["paid"]!=[operation_mean(r,"CCX")+operation_mean(r,"CCZ")+operation_mean(r,"CSWAP")
                       for r in (pair["parent"],pair["candidate"])]:
        raise ValueError("Native paid total disagrees with the per-operation counts")
    parent=official_receipts(BASE,base)
    official=official_receipts(RUN,sha)
    failures=json_read(RUN/"official-error-pairs.json")
    inherited=json_read(RUN/"parent-official-error-pairs.json")
    for key,summary in (("value","value_errors"),("phase","phase_errors")):
        if sum(row["after"][key] for row in failures)!=sum(row[summary] for row in official):
            raise ValueError("The replay did not cover the candidate's official errors")
        if sum(row[key] for row in inherited["parent"])!=sum(row[summary] for row in parent):
            raise ValueError("The replay did not cover the parent's official errors")
    rows = [*((x["before"],x["after"]) for x in failures),
            *zip(inherited["parent"],inherited["candidate"],strict=True)]
    if any(a[k]!=b[k] for a,b in rows for k in keys):
        raise ValueError("A same-input replay of an official error changed the quantum state")
    delta, = RUN.glob("*_delta.zip")
    binary, = RUN.glob("*.kmb.zst")
    with ZipFile(delta) as archive:
        manifest=json.loads(archive.read("manifest.json"))
        if archive.testzip() or (manifest["parent_sha256"],manifest["sha256"])!=(base,sha):
            raise ValueError("The measured circuit and delta do not have the same digest")
    if full_digest(binary)!=sha:
        raise ValueError("The standalone KMB does not deserialize to the measured SHA")
    crt=json_read(WORK/"normalization-crt.json")
    physical=json_read(WORK/"normalization-block-inputs.json")
    scale=json_read(WORK/"scale.json")
    if crt["sha256"]!=base or physical["sha256"]!=base or not physical["symbolic_locator_round_trip"]:
        raise ValueError("The physical CRT certificate is not bound to the measured parent")
    if len(crt["sites"])!=7 or any([sqrt(x) for x in r["modulus"][::2]] not in scale["factors"]
                                  for r in crt["sites"]):
        raise ValueError("The fixed moduli do not match the independent amplitude gauge")
    proof=subprocess.run([lean,"-DwarningAsError=true",str(HERE/"CoherentLocatorWeight.lean")],
                         check=True,capture_output=True,encoding="utf-8").stdout
    if proof.count("does not depend on any axioms")!=3:
        raise ValueError("A local identity gained a Lean axiom dependency")
    (RUN/"lean.log").write_text(proof,encoding="utf-8")
    return build,pair,parent,official,physical,crt,delta,binary


def report(build,pair,parent,official,physical,crt,delta):
    sha,base=build["sha256"],build["parent_sha256"]
    before,after=pair["paid"]
    lines=[
        "# 900Qの未知ロケータ、位相重み、規格化の作業線",
        "",
        "## PR #682を移植するための照合",
        "",
        "#682は、中間値を消した量子線を別の処理で再使用し、既存の内部インターフェースで12Qを削減した。"
        "通常プロファイルは298,473 paid。固定次数で生成した位相段は286,125、115,605、72,357 paid。"
        "供給済みのロケータと保持35症候を受け取る。独立の広い256件では不一致66件、固定128件では0件だった。"
        "生の70症候からの動的な次数選択は今後の統合作業として記録されている。 "
        "[PR #682の実装と原票](https://github.com/corcondor/gvqcc/blob/157a6702da61297ff446a5f8924862e1c719605e/research/dqi-unified-integration-20261211/INTEGRATION_JA.md)",
        "",
        f"`{base[:8]}` の実KMBをSHA照合し、振幅規格化の入口に再使用できる0状態の量子線を"
        f"{len(physical['clean_at_start'])}本特定した。命令を追跡して個々の線を確認した。"
        f"左入力336ビットは420ビットのロケータの部分空間で、各ブロックは48ビットの"
        r"剰余 $D\bmod q_i^2$ を受け取る。右入力336ビットはロケータとは独立な同時入力である。"
        f"7ブロックで全420ビットの基底を比較し、7本の異なる二次式を復元した。"
        f"位相走査の入口で直接空いている線は10本だった。 [作業線と入力の追跡]({LABEL}/normalization-block-inputs.json) · "
        f"[全基底のCRT検証]({LABEL}/normalization-crt.json) · [位相走査の測定]({LABEL}/phase-weight-wires.json)",
        "",
        "## 同じ入力・測定seedでの全回路",
        "",
        f"900Qの全KMB `{sha[:8]}` は、各評価点の量子ロケータから根の指示値を作り、"
        "その値を公開マスクと振幅に掛けて位相を付与する。1,024件で全量子線、公開マスク、位相が親回路と一致した。"
        f"命令数は{build['instructions']:,}。平均paidは **{before:,.5f} → {after:,.5f}（{after-before:+,.2f}）**。"
        f" [同一条件のNative原票]({LABEL}/paired.json)",
        "",
        "| 実行命令の平均 | 親 | 候補 | 差 |",
        "| --- | ---: | ---: | ---: |",
    ]
    for name in ("CCX","CCZ","CSWAP"):
        first,second=[operation_mean(pair[k],name) for k in ("parent","candidate")]
        lines.append(f"| {name} | {first:,.5f} | {second:,.5f} | {second-first:+,.5f} |")
    lines.extend(("", "分解した根重みを明示的に作る方式は、4,025個の通常セルで実行時にCCXを1回増やし、"
                  "元のCCZを除く。早く消した部分積の測定位相を戻すため、2分の1の確率でCCZを実行する。"
                  "各セルではHMRとリセットの合計、元から見えていた測定コインの位置を維持する。"
                  f" [生成器]({SOURCE}/locator_sweep_weights.py)","",
                  "## 公式両saltの全回路",
                  "",
                  "各SHA自身から入力と測定seedを再生成し、各saltで102,400件を実行した。",
                  "",
                  "| KMB | salt | 平均paid | 復元誤り | 位相誤り | 判定 |",
                  "| --- | --- | ---: | ---: | ---: | --- |"))
    for panel in (parent,official):
        for row in panel:
            lines.append(f"| `{row['sha256'][:8]}` | {row['salt'] or '既定'} | {row['mean_paid']:,.5f} | "
                         f"{row['value_errors']} | {row['phase_errors']} | {row['status']} |")
    lines.extend(("", f"候補の復元誤り1件は同じ入力と測定seedの親でも再現した。親の公式検証で出た位相誤り2件も"
                  f"候補で再現した。両saltの位相誤り0件は候補自身の入力集合での測定値。"
                  f"全回路のpaid削減と35係数×34係数の一括置換は未達。 "
                  f"[候補の公式原票]({LABEL}/official.json) · [候補側反例の照合]({LABEL}/official-error-pairs.json) · "
                  f"[親側反例の照合]({LABEL}/parent-official-error-pairs.json)","",
                  "## 位相と多項式の接続", "",
                  r"各点 $a$ で $g_a=[D(a)=0]$ とし、もとの位相ビットを $g_a(u_a\oplus\bigoplus_j m_{aj}k_{aj})$ と書く。"
                  r" $k_{aj}$ は回路内の振幅評価、$m_{aj}$ は公開ビットである。$g_a$ と各 $k_{aj}$ のCZを公開ビットで選び、"
                  r" $g_au_a$ のCZと合成した。これにより公開マスクを制御線にまとめるCNOTを位相の周囲から除いた。 "
                  f"[Lean局所証明]({SOURCE}/CoherentLocatorWeight.lean) · [Lean出力]({LABEL}/lean.log)","",
                  r"復元したCRTの左側は $D\bmod q_i^2$ まで確定した。右側を35係数×34係数の積の共通係数に変換し、"
                  "既存の規格化と逆計算の両方に同じ積を使う物理接続が残る。多項式用の出力バンクを別に置くと900Qを超える。"
                  "有限体上の高次数点と重複評価は Ballet らの §5.2、補助線を増やさない加算型の可逆カラツバは van Hoof の §4.3 を参照。 "
                  "[Ballet ら、2021](https://doi.org/10.1070/RM9928) · [van Hoof、2019](https://arxiv.org/html/1910.02849v2#S4.SS3)","",
                  "## 再現", "",
                  f"親 `{base}` と [差分ZIP](deltas/{delta.name}) を使う。ZIP内の `apply_delta.py` が親のSHAを照合して"
                  f"完全KMB `{sha}` を復元する。", "",
                  "生成器の再実行には `source/` と親の生成に使ったNative実行環境を使用する。`locator_sweep_weights.py` の `--emit --official` で"
                  "全KMB生成と公式両salt、`--emit --audit` で既存の公式反例を同じ入力と測定seedで両回路に再生する。"
                  "`normalization_block_inputs.py --parent` と `normalization_crt.py` でCRT入力の基底を検査できる。", ""))
    return "\n".join(lines)


def run(lean, publish):
    build,pair,parent,official,physical,crt,delta,binary=checked(lean)
    compare=json_read(WORK/"normalization-probe.json")
    test=compare["cuts"]["17090650"]
    if compare["sha256"]!=build["parent_sha256"] or test["mismatches"]["D"]!=[0,0]:
        raise ValueError("The independent Native cut probe did not agree on the locator")
    selected=dict(shots=compare["shots"],retained=compare["retained"],training=compare["training"],
                  parent_sha256=compare["sha256"],decoder_body_instruction=17090650,
                  locator_mismatches=test["mismatches"]["D"],
                  preimage_mismatches=test["mismatches"]["K_preimage"],
                  witness=test["first_witness"]["K_preimage"])
    explanation=[
        r"位相振幅の係数を逆順にした $K_{\mathrm{rev}}$ について、三角せん断の候補は "
        r"$K_{\mathrm{rev}}=(T^{35}D(1/T))Z\pmod{T^{35}}$ となる。$D$ がモニックなので定数項は1で、"
        "積に必要な可変係数は34個である。実回路の規格化の直前から、この式で定義した"
        f" $Z$ を固定の線形変換で取り出せるかをNativeで照合した。独立{compare['retained']-compare['training']}件で"
        f"ロケータの不一致は0件、$Z$ の不一致は{selected['preimage_mismatches'][1]}件。"
        "同じ物理状態のXOR関係を保てない反例も記録した。"
        f" [Nativeの物理境界照合]({LABEL}/normalization-probe-summary.json)",
        "",
    ]
    contents=report(build,pair,parent,official,physical,crt,delta).replace("## 再現", "\n".join(explanation)+"\n## 再現")
    files={NOTE:contents.encode("utf-8"), f"deltas/{delta.name}":delta.read_bytes()}
    files[f"{LABEL}/normalization-probe-summary.json"]=(json.dumps(selected,indent=2)+"\n").encode("utf-8")
    for path in RUN.iterdir():
        if path.suffix in (".json",".jsonl",".log"):
            files[f"{LABEL}/{path.name}"]=path.read_bytes()
    for name in ("phase-weight-wires.json","paired-physical-chart.json","scale.json",
                 "normalization-block-inputs.json","normalization-crt.json"):
        files[f"{LABEL}/{name}"]=(WORK/name).read_bytes()
    for name in ("CoherentLocatorWeight.lean","locator_sweep_weights.py","physical_locator_code.py",
                 "locator_weight_chart.py","normalization_block_inputs.py","normalization_crt.py",
                 "normalization_seam.py","normalization_probe.py","locator_scale_geometry.py","record_locator_weight.py"):
        files[f"{SOURCE}/{name}"]=(HERE/name).read_bytes()
    outputs=ROOT/"outputs"
    local=outputs/"GVQCC_900Q_locator_weight_crt_report.md"
    local.write_text(contents,encoding="utf-8")
    path=outputs/binary.name
    if not path.exists():
        path.hardlink_to(binary)
    package=outputs/f"GVQCC_900Q_{build['sha256'][:8]}_locator_source_and_receipts.zip"
    with ZipFile(package,"w",ZIP_DEFLATED) as archive:
        for name,data in files.items():
            archive.writestr(name,data)
        for name in ("integrate_polynomial_karatsuba.py","polynomial_karatsuba.py","residues.py",
                     "full_residue_phase.py","half_bezout_karatsuba.py","jet_product_karatsuba.py",
                     "integrate_long_range.py","record_polynomial_karatsuba.py"):
            archive.write(HERE/name,f"{SOURCE}/{name}")
        archive.write(WORK/"normalization-probe.json",f"{LABEL}/normalization-probe.json")
        for name in ("work/norm900/baseline-phase-cells.tsv","work/norm900/class_integration/upstream/standalone_generator.py",
                     "work/wronskian_phase/full-residue/residue-bases.json","work/fda-paid/phase_projection.py"):
            archive.write(ROOT/name,f"source/{name}")
    with ZipFile(package) as archive:
        if archive.testzip() is not None:
            raise ValueError("The reproducibility bundle failed its integrity check")
    if publish:
        sys.path.insert(0,str(ROOT/"work/fda-paid"))
        from publish_projection import BRANCH, REPO, publish as commit_files

        receipt=commit_files(files,message="Record the 900Q coherent locator and physical CRT input checks")
        receipt["url"]=f"https://github.com/{REPO}/blob/{receipt['commit']}/{BRANCH}/{NOTE}"
        (WORK/"publication.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
        print(json.dumps(receipt),flush=True)
    print(json.dumps(dict(report=str(local),kmb=str(path),reproduction=str(package))),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean",default="lean")
    parser.add_argument("--publish",action="store_true")
    args=parser.parse_args()
    run(args.lean,args.publish)
