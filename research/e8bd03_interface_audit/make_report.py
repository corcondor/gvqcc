"""Build an evidence-linked, per-PR ledger without adding incompatible savings."""
import gzip
import json
from pathlib import Path
import zipfile

ROOT=Path(__file__).resolve().parent
# Interpretations below are admission decisions, not extra claims of measured gain.
DECISIONS={
350:('全回路の報告','零入力shadowと短い厳密判定','合法な復元済みシンドロームという前提を境界で証明する必要があります。採用版より778静的paid多い報告です。'),
351:('局所回路','再帰復帰時の逆元キャッシュ','零剰余の空き語と子再帰の参照範囲が必要です。可変次数の制御を含む全回路への接続は未実装です。'),
352:('局所葉と後段','GF(8)ノルムで根判定を制御','後段だけで327600静的paidという報告です。全回路317994への直接置換の削減として加算できません。'),
353:('全回路の診断報告','特異chartの座標シフト','局所138→35は親318270→318167の比較です。固定基準からの103削減ではありません。'),
354:('全回路の報告','新しい乱数によるToeplitz56判定','零出力の位相補正です。上流の値復元68件は解決しません。'),
355:('解析のみ','到達可能なノルム関係と位相観測','値だけのrank低下を位相観測まで保存する変換と区別します。paid削減は報告されていません。'),
356:('全回路の報告','厳密な二次ghostとToeplitz32','24次元の残差部分空間を分離する変換です。32次元への射影は残りの状態に対して確率的です。'),
357:('全回路の報告','公開マスクの厳密guard費用','1312件で792 executed paid減という報告です。別selectorと同じ区間なので削減を加算できません。'),
358:('全回路と局所回路の報告','8基点ゲージと条件付き三次位相','同じ位相区間を扱う#362/#363と重なります。既存失敗レーンの位相も変化しています。'),
359:('局所証明と解析','GF(4)のノルムとpolar関係','共同テンソルに対する証明です。全回路のpaid改善や復元修復は報告されていません。'),
360:('全回路selectorと別の局所核','厳密軌道とGF24残差','selectorと852-paidの局所核は別の成果です。残差核を全回路に接続する物理境界は未証明です。'),
361:('全回路の報告','56ビット判定と二次chartと三次位相','shadowを変更後の実テープから再生成する必要があります。静的318030は採用版より36多い報告です。'),
362:('全回路と局所回路の報告','排他的な位相分岐の共用','静的36減でも実行paidは不変という報告です。静的数だけでスコア改善とはしません。'),
363:('全回路と別の局所核','外積とゲージとghostのCRT','#357と同じselectorが重なります。例示した三次ghostを実テープの不変量と同一視できません。'),
364:('局所回路','8回の有限体評価による残差判定','900Qの746-paidは残差核の局所費用です。全回路の総paidから差し引けません。'),
365:('全回路の報告','固定した不変量の軌道と三次位相','1312件で22 executed paid減という報告です。#360の全探索版より優れるという比較ではありません。'),
366:('全回路と局所回路の報告','到達可能guardを9個から3個へ共用','位相制御の到達可能性が前提です。CI失敗は標準公理まで拒否する検査によるものです。'),
367:('全回路と局所回路の報告','情報消失前のchartとHMR位相返済','入口の特異chartを全入力に拡張したとはいえません。Lean定義の等値判定不足でCIが失敗しています。'),
368:('局所回路','残差が零の座標を作業線に借用','896Qは構成した局所区間だけです。実際の全回路の幅ピークを896Qにした証拠ではありません。'),
369:('全回路と別の局所核','重複根を含むCRTと離散輸送','48ビット等の混合上界は条件付きです。#361より弱い確率保証と別の残差核の費用を分けます。'),
370:('全回路の報告','軌道と厳密な支持数による採否','局所費用の単調性はあります。故障状態を含む全域の位相保存までは証明されていません。'),
371:('全回路の報告','三次ghostと36ビット判定','二次24ビットとは異なる厳密部分空間です。物理shadowを再生成しても密入力68件は残る報告です。'),
372:('全回路と局所回路の報告','位相観測の随伴と座標輸送','4個の観測区間と6個のmuxを含む実装の報告です。各観測の座標と測定履歴を一致させる必要があります。'),
373:('局所回路','rank99のGF24拡大体残差核','668-paidの局所結果です。最初と最後の観測器の三次位相負債が残り、全回路への置換は未実施です。'),
374:('全回路と局所回路の報告','軌道と三項共用と三次shadow','#363と#371を単純に足さず、生成したテープについて報告しています。密入力68件は残ります。'),
375:('別々の2全回路の報告','4026項guard費用と情報消失前の位相','2実験を1個の削減として扱えません。局所の正規化モデルと実回路の成功範囲を区別します。'),
376:('全回路と局所回路の報告','厳密軌道と疎な二次/三次ghost','先行#372/#371との比較です。採用版との優越は示されず、位相差と命令数増大も残ります。'),
377:('別々の2全回路の報告','Hybrid12ゲージと三次Toeplitz36','採用版より通常平均1.9765625少ない未修復版と、零位相を直した高費用版を区別します。'),
378:('全回路と局所回路の報告','GF(8)/GF(16)支持数とselector圧縮','#371に対する2255減です。通常平均は採用版より14.115多い報告です。carry局所回路は独立に再検査しました。'),
379:('全回路の報告','#360軌道を#372の実観測器へ接続','318k帯の別親との差ではなく実テープの比較です。それでも通常平均は採用版より13.8359375多い報告です。'),
380:('全回路の報告','CRT48とguard予備費と到達可能共用','通常平均は採用版より22.408多い報告です。固定因子GやX+1だけでは68件全体を説明できません。'),
381:('固定基準の生成元に関する報告','安全な軌道採否と疎な二次漸化式','32ビット版でありe8bd03の24ビット版とは別ハッシュです。全生成ソースはPR内にありません。'),
382:('全回路と局所解析の報告','shadow古典線の生存解析','502554減は命令数です。paid減ではありません。#376のビット範囲を#381へそのまま移してはいけません。'),
383:('全回路の診断報告','q548の反例と別の28ビット判定','q548は局所12ビットの零判定です。1815合法入力の33反例により大域的零判定への置換が棄却されています。'),
}

def main():
    index=json.loads((ROOT/'audit_index.json').read_text(encoding='utf-8'))
    lean=json.loads((ROOT/'lean_receipt.json').read_text())
    by_head={r['head']:r['number'] for r in index['rows']}
    lines=['# #350以降のPR監査台帳','',
        '固定基準は e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43 です。以下の費用や全回路結果は各PRの報告値であり、今回の全回路再実測値ではありません。今回取得した差分、証明、CIの実ログを同梱しました。', '',
        f"取得時点の対象は#350〜#{index['latest_pr']}の{index['expected']}件です。開いているPR、閉じたPR、並行ブランチを区別せず取得しました。取得エラーは{len(index['errors'])}件でした。正確な取得時刻と全SHAは [audit_index.json](audit_index.json) にあります。",'',
        '| PR | 直接の親 | 成果の範囲 | 接続時に監査する条件 | 当該SHAに関連するPR用CI |',
        '|---|---|---|---|---|']
    for r in index['rows']:
        n=r['number'];scope,interface,decision=DECISIONS[n]
        runs=[x for x in r['workflow_runs'] if x['event']=='pull_request']
        failures=[x for x in runs if x['conclusion']=='failure']
        status='失敗あり' if failures else '取得した実行は成功' if runs else '実行なし'
        parent=f"#{by_head[r['base']]}" if r['base'] in by_head else r['base'][:12]
        lines.append(f"| [#{n}]({r['url']}) | {parent} | {scope} | {interface} | {status} |")
    lines+=['','PRイベントのCIには、GitHubが合成したマージ参照の検査が含まれます。headそのものの局所再検査は、別途記録した元ソースのSHAで識別します。ジョブのないpush失敗も原データに残し、回路テストの失敗と同一視しません。','',
        '## 各PRの差分と採否の判断','',
        '以下の判断は、この監査で設けた接続条件に対する解釈です。原典にない削減量や全入力の正しさは追加していません。']
    for r in index['rows']:
        n=r['number'];scope,interface,decision=DECISIONS[n]
        lines+=['',f"### #{n}: {r['title']}",'',decision,'',
            f"原典: [PR #{n}]({r['url']})、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/{r['head']})。差分の起点は `{r['merge_base']}`、終点は `{r['head']}` です。",'',
            f"取得した差分は{r['changed_file_count']}ファイルです。 [原差分](evidence/pr{n}/diff.patch.gz)、[変更後ソース](evidence/pr{n}/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr{n}/github.json.gz) に保存しました。",'']
        for file in r['source_files']:
            url=f"https://github.com/corcondor/gvqcc/blob/{r['head']}/{file['path']}"
            lines.append(f"- [{file['path']}]({url}) — SHA-256 `{file['sha256']}`。")
        lines+=['','PR用CIの実行結果:','']
        for run in r['workflow_runs']:
            lines.append(f"- [{run['name']}]({run['url']})：{run['event']}、{run['conclusion'] or run['status']}。")
        tests=[x for x in lean['rows'] if x['pr']==n]
        if tests:
            lines+=['','今回の元ソースの局所再検査:','']
            for t in tests:
                result='成功' if t['strict_success'] else 'MathlibがこのPCにないため実行不可' if t['missing_local_mathlib'] else '失敗'
                log=t['log'].replace('\\','/')
                lines.append(f"- `{t['path']}`：{result}。[ログ]({log})。元ソースの表示対象は{t['expected_axiom_prints']}宣言です。")
        else:lines+=['','このPR差分には新しいLeanファイルがありません。']
    (ROOT/'PR_AUDIT.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')

if __name__=='__main__':main()
