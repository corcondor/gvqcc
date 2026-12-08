"""Concurrent, atomic and compressed native batch persistence in one small database."""
import sqlite3
import json
import zlib
from pathlib import Path

def open_store(root):
    db_path=Path(root)/'batches.sqlite'
    with sqlite3.connect(db_path) as db:
        db.execute('CREATE TABLE IF NOT EXISTS batches (tag TEXT NOT NULL,idx INTEGER NOT NULL,data BLOB NOT NULL,PRIMARY KEY(tag,idx)) WITHOUT ROWID')
    def fetch(tag,idx):
        with sqlite3.connect(db_path,timeout=60) as db:
            hit=db.execute('SELECT data FROM batches WHERE tag=? AND idx=?',(tag,int(idx))).fetchone()
        return json.loads(zlib.decompress(hit[0])) if hit else None
    def save(tag,idx,row):
        payload=zlib.compress(json.dumps(row,separators=(',',':')).encode(),4)
        with sqlite3.connect(db_path,timeout=60) as db:
            db.execute('INSERT OR IGNORE INTO batches VALUES (?,?,?)',(tag,int(idx),payload))
            old=db.execute('SELECT data FROM batches WHERE tag=? AND idx=?',(tag,int(idx))).fetchone()[0]
        assert old==payload
    return save,fetch
