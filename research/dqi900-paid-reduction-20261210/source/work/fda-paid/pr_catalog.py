"""Collect a GitHub PR inventory with source pointers and complete changed paths."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from time import sleep

OWNER = "corcondor"
REPO = "gvqcc"
PROJECT = f"repos/{OWNER}/{REPO}"
PR_FIELDS = """
  number title body state isDraft createdAt updatedAt mergedAt
  baseRefName baseRefOid headRefName headRefOid mergeCommit {oid}
  url additions deletions changedFiles
  files(first:100) {totalCount pageInfo {hasNextPage} nodes {path changeType additions deletions}}
"""
DOMAINS = {
    "dqi": r"\bdqi(?=[\b\d_\-]|\W|$)|\bdqi\b|berlekamp|(?:88\d|900)\s*q\b|decoded quantum|stochastic reduc|frobenius",
    "chemistry": r"chemistry|dfthc|femoco|qrom|angle.loader|chem[-_](?:solver|loader)|hemiltonian|ハミルトニアン|化学",
    "invsqrt": r"invsqrt|inverse.square.root|(?<!\d)(?:22|24|32|34|35|36|37)\s*q\b|reciprocal.sqrt",
    "verification": r"lean|native|oracle|replay|reproduc|counterexample|receipt|verify|verification|verifier|検証|反例",
}

def api(endpoint, *flags, payload=None):
    cmd = ["gh", "api", endpoint, *flags]
    if payload is not None:
        cmd.extend(["--input", "-"])
    p = subprocess.run(cmd, input=None if payload is None else json.dumps(payload), capture_output=True,
                       encoding="utf-8", timeout=75, check=False)
    if p.returncode:
        raise RuntimeError(p.stderr.strip()[:450] or f"gh {endpoint} returned {p.returncode}")
    return json.loads(p.stdout)

def files_via_rest(number):
    pages = api(f"{PROJECT}/pulls/{number}/files?per_page=100", "--paginate", "--slurp")
    return [{"path": f["filename"], "changeType": f["status"].upper(),
             "additions": f["additions"], "deletions": f["deletions"],
             **({"previousPath": f["previous_filename"]} if "previous_filename" in f else {})}
            for page in pages for f in page]

def read_prs(numbers):
    fields = "\n".join(f"p{n}:pullRequest(number:{n}){{{PR_FIELDS}}}" for n in numbers)
    query = f'query {{ repository(owner:"{OWNER}",name:"{REPO}") {{ {fields} }} }}'
    for attempt in range(2):
        try:
            data = api("graphql", payload={"query": query})["data"]["repository"]
            if set(data)!={f"p{n}" for n in numbers} or any(not p for p in data.values()):
                raise RuntimeError("GraphQL did not return all requested PRs")
            for number in numbers:
                p=data[f"p{number}"]
                connection = p.pop("files")
                files = connection["nodes"]
                if len(files) != p["changedFiles"] or connection["pageInfo"]["hasNextPage"]:
                    files = files_via_rest(number)
                if len(files) != p["changedFiles"] or len({f["path"] for f in files}) != len(files):
                    raise RuntimeError(f"changed files did not match GitHub's count in #{number}")
                p["files"] = files
            return list(data.values())
        except (RuntimeError, subprocess.TimeoutExpired, ValueError, KeyError):
            if attempt == 0 and len(numbers) <= 4:
                sleep(1)
                continue
            if len(numbers) == 1:
                raise
            break
    mid=len(numbers)//2
    return read_prs(numbers[:mid]) + read_prs(numbers[mid:])

def catalog(start, through):
    pages = api(f"{PROJECT}/pulls?state=all&per_page=100&sort=created&direction=asc","--paginate","--slurp")
    snapshot = {p["number"]:p for page in pages for p in page
                if start <= p["number"] and (through is None or p["number"] <= through)}
    if not snapshot:
        raise ValueError("no PRs in the range")
    through = through if through is not None else max(snapshot)
    numbers = sorted(snapshot)
    groups = [numbers[i:i+24] for i in range(0,len(numbers),24)]
    records=[]
    with ThreadPoolExecutor(max_workers=5) as pool:
        pending=[pool.submit(read_prs,group) for group in groups]
        for job in as_completed(pending):
            result=job.result()
            records.extend(result)
            print(f"verified PR bodies and change lists: {len(records)}/{len(numbers)}",file=sys.stderr,flush=True)
    records.sort(key=lambda p:p["number"])
    if [p["number"] for p in records] != numbers:
        raise ValueError("missing or duplicated pull request in result")
    for p in records:
        if p["headRefOid"]!=snapshot[p["number"]]["head"]["sha"]:
            raise ValueError(f"PR #{p['number']} changed during collection")
        body=p.pop("body") or ""
        paths="\n".join(f["path"] for f in p["files"])
        all_text="\n".join((p["title"],body,paths))
        p["topics"]=[name for name,rule in DOMAINS.items() if re.search(rule,all_text,re.I)]
        p["prRefs"]=sorted({int(n) for n in re.findall(r"(?:\bPR\s*#|corcondor/gvqcc/pull/)(\d+)",all_text,re.I)
                           if int(n) in snapshot and int(n)!=p["number"]})
        p["sha256Mentions"]=sorted(set(re.findall(r"\b[0-9a-f]{64}\b",body,re.I)))
        p["bodySha256"]=sha256(body.encode("utf-8")).hexdigest()
        p["bodyBytes"]=len(body.encode("utf-8"))
        p["hasReceiptPaths"]=any(re.search(r"receipt|ledger|official|native", f["path"],re.I) for f in p["files"])
    summary=dict(repo=f"{OWNER}/{REPO}",start=start,through=through,count=len(records),
                 missing=sorted(set(range(start,through+1))-set(numbers)),
                 states=dict(Counter(p["state"] for p in records)),
                 topics=dict(Counter(topic for p in records for topic in p["topics"])),
                 changed_file_entries=sum(len(p["files"]) for p in records),
                 bodies=sum(p["bodyBytes"]>0 for p in records))
    return records, summary

def jsonl(records):
    return "".join(json.dumps(p,ensure_ascii=False,separators=(",",":"))+"\n" for p in records)

def main():
    args = ArgumentParser(description=__doc__)
    args.add_argument("--start",type=int,default=1)
    args.add_argument("--through",type=int)
    args.add_argument("--out",type=Path,required=True)
    options=args.parse_args()
    records,summary=catalog(options.start,options.through)
    options.out.mkdir(parents=True,exist_ok=True)
    (options.out/"summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    for i in range(0,len(records),100):
        chunk=records[i:i+100]
        name=f"{chunk[0]['number']:04d}-{chunk[-1]['number']:04d}.jsonl"
        (options.out/name).write_text(jsonl(chunk),encoding="utf-8")
    print(json.dumps(summary,ensure_ascii=False))

if __name__=="__main__":
    main()
