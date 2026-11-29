"""Pin every PR >=350, including parallel branches, with source and CI evidence.

Read-only GitHub requests; gh handles credentials without persisting tokens.
Raw API responses/patches/logs are compressed to reduce local storage use.
"""
from __future__ import annotations
import concurrent.futures as cf
import argparse
import datetime as dt
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
API = "repos/corcondor/gvqcc"
PIN = "e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43"

def run(*args):
    p = subprocess.run(args, cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if p.returncode:
        raise RuntimeError(f"{args[:3]}: {p.stderr.decode('utf-8', 'replace')[:500]}")
    return p.stdout

def api(endpoint):
    return json.loads(run("gh", "api", endpoint))

def pages(endpoint, key=None):
    rows = []
    for page in range(1, 1000):
        sep = "&" if "?" in endpoint else "?"
        data = api(f"{endpoint}{sep}per_page=100&page={page}")
        part = data[key] if key else data
        rows.extend(part)
        if len(part) < 100:
            return rows
    raise RuntimeError("pagination did not terminate")

def save(path, value):
    raw = json.dumps(value, ensure_ascii=False, indent=2).encode() + b"\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(raw, mtime=0))

def audit(pr):
    n = pr["number"]
    out = ROOT / "evidence" / f"pr{n}"
    out.mkdir(parents=True, exist_ok=True)
    cached_evidence = out / "github.json.gz"
    cached = json.loads(gzip.decompress(cached_evidence.read_bytes())) if cached_evidence.exists() else None
    if "changed_files" not in pr:
        pr = api(f"{API}/pulls/{n}")
    head, base = pr["head"]["sha"], pr["base"]["sha"]
    if cached and cached['pr']['head']['sha'] != head:
        cached = None
    assert run("git", "rev-parse", f"refs/remotes/audit-pr/{n}").decode().strip() == head
    merge_base = run("git", "merge-base", base, head).decode().strip()
    changed = run("git", "diff", "--name-status", merge_base, head).decode().splitlines()
    patch = run("git", "diff", "--binary", merge_base, head)
    (out / "diff.patch.gz").write_bytes(gzip.compress(patch, mtime=0))
    def get(key, endpoint, pagination_key=None):
        if cached and cached['pr']['head']['sha'] == head:
            return cached[key]
        return pages(endpoint, pagination_key)
    files = get('files', f"{API}/pulls/{n}/files")
    comments = get('comments', f"{API}/issues/{n}/comments")
    reviews = get('reviews', f"{API}/pulls/{n}/reviews")
    review_comments = get('review_comments', f"{API}/pulls/{n}/comments")
    checks = get('checks', f"{API}/commits/{head}/check-runs", "check_runs")
    statuses = get('statuses', f"{API}/commits/{head}/statuses")
    runs = get('workflow_runs', f"{API}/actions/runs?head_sha={head}", "workflow_runs")
    # Capture every run at this head, including pushes and non-PR events.
    jobs, artifacts, log_errors = {}, {}, []
    for r in runs:
        rid = r["id"]
        jobs[str(rid)] = cached['jobs'][str(rid)] if cached else pages(f"{API}/actions/runs/{rid}/jobs", "jobs")
        artifacts[str(rid)] = cached['artifacts'][str(rid)] if cached else pages(f"{API}/actions/runs/{rid}/artifacts", "artifacts")
        for job in jobs[str(rid)]:
            if job["status"] != "completed":
                continue
            try:
                if (out / f"job-{job['id']}.log.gz").exists():
                    continue
                log = run("gh", "api", f"{API}/actions/jobs/{job['id']}/logs")
                (out / f"job-{job['id']}.log.gz").write_bytes(gzip.compress(log, mtime=0))
            except Exception as exc:
                log_errors.append({"job": job["id"], "error": str(exc)})
    save(out / "github.json.gz", dict(pr=pr, files=files, comments=comments,
         reviews=reviews, review_comments=review_comments, checks=checks,
         statuses=statuses, workflow_runs=runs, jobs=jobs, artifacts=artifacts,
         log_errors=log_errors))
    snapshots = []
    with zipfile.ZipFile(out / "changed_sources.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for f in files:
            name = f["filename"]
            if f["status"] == "removed":
                continue
            raw = run("git", "show", f"{head}:{name}")
            z.writestr(name, raw)
            snapshots.append(dict(path=name, size=len(raw), sha256=hashlib.sha256(raw).hexdigest()))
    row = dict(number=n, title=pr["title"], url=pr["html_url"],
               state=pr["state"], draft=pr["draft"], merged=pr["merged_at"] is not None,
               head=head, base=base, merge_base=merge_base,
               pinned_baseline=PIN, changed=changed, source_files=snapshots,
               files_api_count=len(files), changed_file_count=pr["changed_files"],
               diff_sha256=hashlib.sha256(patch).hexdigest(),
               lean_files=[x["path"] for x in snapshots if x["path"].endswith(".lean")],
               workflow_runs=[dict(id=r["id"], name=r["name"], status=r["status"],
                   conclusion=r["conclusion"], event=r["event"], url=r["html_url"],
                   head_sha=r["head_sha"]) for r in runs], log_errors=log_errors)
    assert len(files) == pr["changed_files"], (n, len(files), pr["changed_files"])
    (out / "summary.json").write_text(json.dumps(row, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(f"PR {n}: {len(files)} files, {len(row['lean_files'])} Lean, {len(runs)} CI runs, {len(log_errors)} log failures", flush=True)
    return row

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--through',type=int,help='Inclusive snapshot end; excludes this audit PR and later arrivals.')
    parser.add_argument('--exclude-pr',type=int,nargs='*',default=[],help='Audit bookkeeping PRs to omit from the circuit evidence snapshot.')
    args=parser.parse_args()
    prs = [p for p in pages(f"{API}/pulls?state=all&sort=created&direction=desc") if p["number"] >= 350 and (args.through is None or p['number']<=args.through) and p['number'] not in args.exclude_pr]
    save(ROOT / "evidence" / "pulls.json.gz", prs)
    rows, errors = [], []
    def cached(pr):
        path=ROOT/"evidence"/f"pr{pr['number']}"/"summary.json"
        if path.exists():
            row=json.loads(path.read_text(encoding="utf-8"))
            if row["head"] == pr["head"]["sha"]:
                return row
        return audit(pr)
    with cf.ThreadPoolExecutor(max_workers=3) as pool:
        futures={pool.submit(cached,p): p["number"] for p in prs}
        for f in cf.as_completed(futures):
            try: rows.append(f.result())
            except Exception as exc:
                errors.append(dict(pr=futures[f],error=str(exc)))
                print(errors[-1],flush=True)
    receipt=dict(captured_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                 baseline=PIN, scope="all PR numbers >=350 at snapshot, all states",
                 latest_pr=max(p["number"] for p in prs), excluded_prs=args.exclude_pr, expected=len(prs),
                 fetched=len(rows), rows=sorted(rows,key=lambda r:r["number"]),errors=errors)
    (ROOT/"audit_index.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    if errors: raise SystemExit(1)

if __name__ == "__main__": main()
