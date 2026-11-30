"""Persistent D ledger. A receipt row is an externally observable issuance."""
import json
from pathlib import Path
import sqlite3


def wire(x):
    return json.dumps(x,sort_keys=True,separators=(",",":"))


def connect(path, readonly=False):
    if readonly:
        c=sqlite3.connect(Path(path).resolve().as_uri()+"?mode=ro",uri=True,isolation_level=None)
        c.execute("PRAGMA query_only=ON")
    else:
        c=sqlite3.connect(path,isolation_level=None)
        c.execute("PRAGMA synchronous=FULL")
        c.execute("PRAGMA foreign_keys=ON")
    return c


def initialize(path,budget):
    db=connect(path)
    try:
        assert db.execute("PRAGMA journal_mode=WAL").fetchone()[0]=="wal"
        db.executescript("""
            CREATE TABLE wallet(id INTEGER PRIMARY KEY CHECK(id=1), initial INTEGER NOT NULL,
                                fuel INTEGER NOT NULL CHECK(fuel>=0));
            CREATE TABLE receipt(number INTEGER PRIMARY KEY, parent TEXT NOT NULL,
                                 version TEXT NOT NULL,bits TEXT NOT NULL,parity INTEGER NOT NULL);
            CREATE TABLE used(parent TEXT PRIMARY KEY, number INTEGER NOT NULL REFERENCES receipt(number));
            CREATE TABLE debit(attempt INTEGER NOT NULL,operation TEXT NOT NULL,remaining INTEGER NOT NULL);
        """)
        db.execute("INSERT INTO wallet VALUES(1,?,?)",(budget,budget))
    finally:
        db.close()


def fuel(db):
    return db.execute("SELECT fuel FROM wallet").fetchone()[0]


def charge(db,attempt,operation):
    assert db.in_transaction
    changed=db.execute("UPDATE wallet SET fuel=fuel-1 WHERE id=1 AND fuel>0").rowcount
    if changed:
        db.execute("INSERT INTO debit VALUES(?,?,?)",(attempt,operation,fuel(db)))
    return bool(changed)


def receipts(db):
    return db.execute("SELECT number,parent,version,bits,parity FROM receipt ORDER BY number").fetchall()


def account(db):
    return dict(fuel=fuel(db),used=db.execute("SELECT parent,number FROM used ORDER BY parent").fetchall(),
                debits=db.execute("SELECT * FROM debit ORDER BY rowid").fetchall())
