"""Prove the copied HMR guards on the actual decoder operators before emitting them."""
import argparse
import hashlib
import json
import mmap
from pathlib import Path

import numpy as np
from z3 import And, Bool, BoolVal, Implies, If, Not, Or, Solver, Xor, simplify

from port_guard import HERE, Tape, candidates, read_rows


PIN = "a7aa01c6ec22b118ea73612180eb0bfb271d39fe9e0463e8f64d13738e66c571"
FRESH = 1 << 31
TRUE, FALSE = BoolVal(True), BoolVal(False)


def translated_edits(site, start, quantum, classical):
    old_begin, offset = site["parent"]["begin"], 0
    new = site["guarded"]["gates"]
    bits = dict(classical)
    scratch = {}

    def bit(wire):
        if wire is None or wire in bits:
            return bits.get(wire)
        return scratch.setdefault(wire, FRESH + len(scratch))

    edits = []
    for edit in site["edits"]:
        pc = edit["pc"] - old_begin
        removed = len(edit["old"]) // 2
        inserted = len(edit["new"]) // 2
        new_gates = new[pc+offset:pc+offset+inserted]
        if bytes(x[0] for x in new_gates).hex() != edit["new"]:
            raise ValueError("address and opcode splice plans disagree")
        rows = [[raw, [quantum[q] for q in qubits], bit(coin), bit(condition)]
                for raw, qubits, coin, condition in new_gates]
        edits.append((start + pc, removed, rows))
        offset += inserted - removed
    return edits, len(scratch)


class Values:
    def __init__(self, scopes):
        self.solver = Solver()
        self.solver.set(timeout=2500)
        self.scopes = [TRUE] + [Bool(f"scope_{i}") for i in range(scopes)]
        for item, parent in zip(self.scopes[1:], self.scopes):
            self.solver.add(Implies(item, parent))
        self.quantum = {}
        self.classical = {}
        self.counter = 0

    def q(self, wire):
        if wire not in self.quantum:
            self.quantum[wire] = Bool(f"quantum_{wire}")
        return self.quantum[wire]

    def bit(self, wire):
        if wire not in self.classical:
            self.classical[wire] = Bool(f"classical_{wire}")
        return self.classical[wire]

    def exec(self, row):
        raw, q, bit, condition = row
        code = raw & 127
        active = self.scopes[-1]
        if raw & 128:
            active = simplify(And(active, self.bit(condition)))
        if raw == 129:
            self.scopes.append(active)
        elif raw == 1:
            self.scopes.pop()
        elif code == 17:
            self.quantum[q[0]] = simplify(Xor(self.q(q[0]),active))
        elif code == 33:
            self.quantum[q[1]] = simplify(Xor(self.q(q[1]),And(active,self.q(q[0]))))
        elif code == 49:
            self.quantum[q[2]] = simplify(Xor(self.q(q[2]),And(active,self.q(q[0]),self.q(q[1]))))
        elif code in (34, 50):
            a,b = q[-2:]
            swap = And(active,self.q(q[0])) if code == 50 else active
            x,y = self.q(a),self.q(b)
            self.quantum[a],self.quantum[b] = simplify(If(swap,y,x)),simplify(If(swap,x,y))
        elif code in (18, 80):
            self.quantum[q[0]] = simplify(And(Not(active),self.q(q[0])))
            if code == 80:
                self.classical[bit] = simplify(If(active,Bool(f"measurement_{self.counter}"),self.bit(bit)))
                self.counter += 1
        elif code in (64, 65, 66):
            previous = self.bit(bit)
            updated = Not(previous) if code == 66 else BoolVal(code == 65)
            self.classical[bit] = simplify(If(active,updated,previous))
        elif code not in (0, 6, 7, 16, 20, 32, 48):
            raise ValueError(f"unhandled opcode {raw:#x}")

    def prove(self, old, patch):
        code, qubits, _, _ = old
        if code != 49 or [row[0] for row in patch] != [129,80,160,1,177]:
            raise ValueError("replacement is not the pinned HMR guard pattern")
        opening, measure, repay, _, slow = patch
        a, b, target = qubits
        if (measure[1] != [target] or repay[1] != [a,b] or slow[1] != qubits or
            measure[2] != repay[3] or measure[2] < FRESH):
            raise ValueError("HMR phase repayment or fallback operands differ")
        fast, ordinary = self.bit(opening[3]),self.bit(slow[3])
        product = And(self.q(a),self.q(b))
        bad = simplify(And(self.scopes[-1], Or(Not(Xor(fast,ordinary)),
                                              And(fast,Xor(self.q(target),product)))))
        if bad == FALSE:
            return "unsat"
        return str(self.solver.check(bad))


def source_rows(tape, begin, end, geometry):
    for raw,a,b,t,m,c in read_rows(tape,begin,end,geometry):
        yield [raw,list((a,b,t)[:raw >> 4 & 3]),m if raw & 64 else None,c if raw & 128 else None]


def nesting(tape, cuts):
    result, start, depth = {}, 0, 0
    for stop in sorted(cuts):
        for i in range(start,stop,1 << 20):
            raw = tape.ops[i:min(i+(1 << 20),stop)]
            depth += int(np.count_nonzero(raw == 129)) - int(np.count_nonzero(raw == 1))
        result[stop] = depth
        start = stop
    return result


def prove_window(tape, begin, end, edits, levels, cuts):
    state = Values(levels[begin])
    by_pc = {pc:(removed,patch) for pc,removed,patch in edits}
    receipt = []
    for pc,gate in enumerate(source_rows(tape,begin,end,cuts),begin):
        data = by_pc.get(pc)
        if not data:
            state.exec(gate)
            continue
        removed, patch = data
        if not removed:
            for row in patch:
                state.exec(row)
            state.exec(gate)
        elif len(patch) == 3 and patch[0] == gate and [row[0] for row in patch[1:]] == [65,64]:
            for row in patch:
                state.exec(row)
        elif removed == 1:
            result = state.prove(gate,patch)
            receipt.append((pc,result))
            state.exec(gate)
        else:
            raise ValueError("unexpected guarded edit shape")
    return receipt


def main(path):
    source = json.loads((HERE / "guard-sites.json").read_text(encoding="utf-8"))
    with path.open("rb") as file:
        if hashlib.file_digest(file,"sha256").hexdigest() != PIN:
            raise ValueError("the decoder body differs from the commissioned SHA-256")
        memory = mmap.mmap(file.fileno(),0,access=mmap.ACCESS_READ)
        tape = Tape(memory,len(memory))
        sites = {}
        for site,start,quantum,classical in candidates(tape,source):
            edits,count = translated_edits(site,start,quantum,classical)
            datum = (start + len(site["parent"]["gates"]),edits,count)
            if start in sites and sites[start] != datum:
                raise ValueError("different public edits map to the same decoder interval")
            sites[start] = datum
        extra_context = (0,256,1024,4096)
        begins = {start-prefix for start in sites for prefix in extra_context}
        cuts = tape.geometry(begins | {entry[0] for entry in sites.values()})
        levels = nesting(tape,begins)
        outcome = []
        for start,(end,edits,count) in sorted(sites.items()):
            for prefix in extra_context:
                proven = prove_window(tape,start-prefix,end,edits,levels,cuts)
                if all(result == "unsat" for _,result in proven):
                    break
            accepted = all(result == "unsat" for _,result in proven)
            record = dict(start=start,end=end,context=prefix,proved=accepted,proof=proven,
                          private_bits=count,edits=edits if accepted else [])
            outcome.append(record)
            print(start,"proved",sum(r == "unsat" for _,r in proven),"/",len(proven),"context",prefix,flush=True)
        (HERE / "guard-proof.json").write_text(json.dumps(dict(body_sha256=PIN,windows=outcome),indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("body",type=Path)
    main(p.parse_args().body)
