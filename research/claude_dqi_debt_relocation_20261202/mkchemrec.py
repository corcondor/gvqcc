"""Build scrubbed records of the public chemistry swap check from the Kaggle logs.  usage: python -I mkchemrec.py"""
import json
import pathlib
import re

here = pathlib.Path(__file__).resolve().parent
USER = (here / 'kg' / 'dqi34-chemhyb' / 'kernel-metadata.json').read_text(encoding='utf-8').split('"id": "')[1].split('/')[0]


def stdout_of(folder):
    raw = (here / folder / 'log.txt').read_text(encoding='utf-8')
    return ''.join(json.loads('{' + m + '}')['data']
                   for m in re.findall(r'\{("stream_name":"stdout".*?)\}\s*(?=\n|$)', raw))


KEEP = re.compile(r'^\[ *[0-9.]+s\] (candidate |OFFICIAL |chemistry candidates|    \(|best chemistry|RESOURCES|hybrid |'
                  r'COMBINED|CHECK |PUBLIC|saved |zip |files|operation types|register names|summary|dqi 6f|    angle|    submission)'
                  r'|^\[ *[0-9.]+s\]     ')
for folder, name in (('out_chemhyb', 'chemswap_public.log'), ('out_chemstress', 'chemswap_stress.log'),
                     ('out_dqi6f', 'dqi6f_check.log')):
    lines = [l.replace(USER, 'ME') for l in stdout_of(folder).splitlines()
             if KEEP.search(l) and not re.search(r'^\[ *[0-9.]+s\]     /kaggle/input', l)]
    (here / name).write_text('\n'.join(l[:1500] for l in lines) + '\n', encoding='utf-8')
    print(name, len(lines), 'lines')

credits = """# 化学の差し替え一式(未提出)の由来

元の作者: **Syed Asad Ali**(Apache-2.0、q36c の NOTICE を保持)。

- invsqrt `c04bf1d0` と dqi `3fb3bafb`: 現行の提出(q36c)と同じもの。由来は q36c の CREDITS_AND_NOTICE のとおり。
- 化学(angle 回路 15 本と npz): goodpjw2008 の公開 Kaggle ノートブック "QCC | Shorter Chemistry Loaders"(Apache-2.0)の出力。
  系譜は Team ThemBones(Danish Ali)、Almond Labs、maoxin123、および各 NOTICE に名前のある先行者です。
- 同系の 3,225 paid の読み出し回路は aaronflouro の公開バンドル(Apache-2.0、NOTICE あり)にもあります。提出する場合は、
  その NOTICE も由来に加えます。

公開回路の後加工だけの提出は、賞の対象外です。このファイル群は検証の記録で、回路本体は含みません。
"""
(here / 'chemswap_CREDITS.md').write_text(credits, encoding='utf-8')

section = """
## 2026-12-03 追記(3): 化学を公開の 3,225 paid 版へ差し替えた一式の公式検証(未提出)

現行の dqi `3fb3bafb` と invsqrt `c04bf1d0` はそのまま、化学だけを公開版(goodpjw2008、3,262 → 3,225 paid/pass、128 量子ビット)に
差し替えた一式を、Kaggle の非公開カーネルで公式の検証器にかけました(`results/chemistry_swap_check.log`)。

| 課題 | salt | 結果 | コスト |
|---|---|---|---:|
| 化学 | 空 / notebook-verification / 新規 | PASS | 244,316,574.14(現行 247,459,615.33) |
| invsqrt | 空 / 新規 | PASS | 60,159.25 |
| dqi | 空 | PASS(値の誤り 1、位相の誤り 0) | 306,423,123,330 |
| dqi | 新規 | PASS(誤り 0) | 305,023,083,798 |

- 総合の計算値: DQI の誤り 0 のコストで **33.61664**、空の salt の値(誤り 1)で 33.56537。現行は 33.47371(公開スコアと一致)。
  現行の公開スコアが誤り 0 の計算と一致するので、採点側でも 33.6166 付近になる見込みです(未提出なので未確認)。
- 「DQI の誤り 0」は、空の salt では満たしません。これは変えていない現行 DQI の性質です。
- 化学は 1 アドレスあたり 1,024 ショット(計 1,248,256)でも、空と新規の salt で PASS です(`results/chemistry_swap_stress.log`、
  その後に更新された npz、コスト 244,309,440.86)。
- 公開の一式をそのまま使うと、invsqrt も公開版(60,127.79)になり 33.62175〜33.62283 です。これは別の選択肢です。
- konrad の `6f292c66` DQI は PASS ですが、Toffoli は同じで利点はありません(`results/dqi6f_check.log`)。
- 公開回路の後加工だけの提出は、賞の対象外です。
"""
readme = here / 'README.md'
text = readme.read_text(encoding='utf-8')
if '追記(3)' not in text:
    readme.write_text(text.rstrip('\n') + '\n' + section, encoding='utf-8')
    print('README appended')
