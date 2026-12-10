"""Check and resynthesize paid products on both actual angle-loader trajectories."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import struct
import sys
from types import ModuleType
from zipfile import ZipFile
import numpy as np

def setup_tools(reproduction):
    modules = {}
    with ZipFile(reproduction) as z:
        for name in ("loader_codec","optimize_chem_truth","fuse_loaders"):
            module = ModuleType(name)
            exec(compile(z.read(f"source/{name}.py"),f"{name}.py","exec"),module.__dict__)
            sys.modules[name] = modules[name] = module
    return modules

def bitplane(vector, bit):
    return int.from_bytes(np.packbits((vector>>bit)&1,bitorder="little").tobytes(),"little")

def scan(codec, represent, bits, wires, width, gates, before, after, private):
    rows=np.concatenate((before,after))
    addresses=np.tile(np.arange(len(before),dtype=np.uint32),2)
    one=(1<<len(rows))-1
    q=[0]*width
    for b,w in enumerate(wires["selection"]):
        q[w]=bitplane(addresses,b)
    for col in range(rows.shape[1]):
        for b,w in enumerate(wires[f"word_{col}"]):
            q[w]=bitplane(rows[:,col],b)
    outputs, changes = [],[]
    for index,(op,args,coin) in enumerate(gates):
        if op==codec.CCX:
            a,b,t=args
            p=q[a]&q[b]
            x=represent(p,q,t,one)
            if x is not None:
                controls=list(bits(x))
                value=0
                for c in controls:
                    value^=q[c] if c!=width else one
                if value!=p or t in controls:
                    raise ValueError("incorrect parity certificate")
                outputs.extend((codec.CX,(c,t),-1) if c!=width else (codec.X,(t,),-1) for c in controls)
                changes.append(dict(index=index,operation="xor",controls=controls,target=t))
            elif p==q[t]:
                outputs.extend(((codec.HMR,(t,),private),(codec.CZ,(a,b),private)))
                changes.append(dict(index=index,operation="measure",controls=[a,b],target=t))
                private+=1
            else:
                outputs.append((op,args,coin))
            q[t]^=p
            continue
        if op==codec.X:
            q[args[0]]^=one
        elif op==codec.CX:
            q[args[1]]^=q[args[0]]
        elif op==codec.HMR:
            q[args[0]]=0
        elif op not in codec.DIAG:
            raise ValueError(f"unsupported loader opcode {op}")
        outputs.append((op,args,coin))
    return outputs,changes,private

def inspect(archive,reproduction):
    m=setup_tools(reproduction)
    codec=m["loader_codec"]
    check=m["fuse_loaders"].trajectory
    logic=m["optimize_chem_truth"]
    digest=lambda blob:sha256(blob).hexdigest()
    files={}
    receipts=[]
    with ZipFile(archive) as z:
        with np.load(BytesIO(z.read("dfthcsos/submission.npz")),allow_pickle=False) as data:
            bank_words=np.split(data["angle_words"],15,axis=1)
        previous=np.zeros_like(bank_words[0])
        for k,word in enumerate(bank_words):
            name=f"angle_k_{k}.kmb"
            raw=z.read("dfthcsos/"+name)
            header,wires,width,gates=codec.load(raw)
            check(codec,wires,width,gates,previous,word)
            private=struct.unpack_from("<I",header,24)[0]
            output,changes,bound=scan(codec,logic.represented,logic.terms,wires,width,gates,previous,word,private)
            if changes:
                header=bytearray(header); struct.pack_into("<I",header,24,bound)
                new=codec.save(header,output)
                _, decoded_wires, decoded_width, decoded=codec.load(new)
                if decoded_width!=width or decoded_wires!=wires or output!=decoded:
                    raise ValueError("serialized loader differs from the checked operations")
                check(codec,decoded_wires,decoded_width,decoded,previous,word)
                files[name]=new
            else:
                new=raw
            record=dict(bank=k,legal_transitions=2*len(word),before=codec.summarize(gates),
                        after=codec.summarize(output),before_sha256=digest(raw),after_sha256=digest(new),edits=changes)
            receipts.append(record)
            print(k,record["before"]["ccx"],record["after"]["ccx"],len(changes),flush=True)
            previous=word
    return receipts,files

def cli():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("reproduction",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    result,loaders=inspect(a.archive,a.reproduction)
    with ZipFile(a.out,"x") as z:
        z.writestr("reachable-receipt.json",json.dumps(result,indent=2)+"\n")
        z.writestr("joint-rank-receipt.json",json.dumps(inspect_pairs(a.archive,a.reproduction),indent=2)+"\n")
        for name,data in loaders.items():
            z.writestr(name,data)

from collections import Counter

def insert(value, basis):
    while value:
        lead=value.bit_length()
        if lead not in basis:
            basis[lead]=value
            return
        value^=basis[lead]

def affine_rank_extension(before,after,one):
    basis={}
    for x in (one,*before):
        insert(x,basis)
    old=len(basis)
    for x in after:
        insert(x,basis)
    return len(basis)-old

def adjacent_pairs(codec,wires,width,gates,before,after):
    rows=np.concatenate((before,after))
    addresses=np.tile(np.arange(len(before),dtype=np.uint32),2)
    one=(1<<len(rows))-1
    q=[0]*width
    for b,w in enumerate(wires["selection"]):
        q[w]=bitplane(addresses,b)
    for col in range(rows.shape[1]):
        for b,w in enumerate(wires[f"word_{col}"]):
            q[w]=bitplane(rows[:,col],b)
    old=None
    data=Counter()
    low=[]
    for index,(op,args,_) in enumerate(gates):
        if op==codec.CCX:
            a,b,t=args
            incoming=q.copy()
            q[t]^=q[a]&q[b]
            if old is not None:
                pc,previous=old
                extension=affine_rank_extension(previous,q,one)
                data[extension]+=1
                if extension<2:
                    backward=affine_rank_extension(q,previous,one)
                    if backward<2:
                        low.append(dict(start=pc,end=index,forward=extension,backward=backward))
            old=(index,incoming)
        elif op==codec.X:
            q[args[0]]^=one
        elif op==codec.CX:
            q[args[1]]^=q[args[0]]
        elif op==codec.HMR:
            q[args[0]]=0
            old=None
        elif op in codec.DIAG:
            old=None
        else:
            raise ValueError(f"unsupported loader opcode {op}")
    return data,low

def inspect_pairs(archive,reproduction):
    m=setup_tools(reproduction)
    codec=m["loader_codec"]
    results=[]
    with ZipFile(archive) as z:
        with np.load(BytesIO(z.read("dfthcsos/submission.npz")),allow_pickle=False) as value:
            words=np.split(value["angle_words"],15,axis=1)
        previous=np.zeros_like(words[0])
        for k,word in enumerate(words):
            name=f"dfthcsos/angle_k_{k}.kmb"
            raw=z.read(name)
            _,wires,width,gates=codec.load(raw)
            counts,upper=adjacent_pairs(codec,wires,width,gates,previous,word)
            results.append(dict(k=k,sha256=sha256(raw).hexdigest(),counts=counts,admitted=upper))
            print(k,dict(counts),upper[:3],flush=True)
            previous=word
    return results

if __name__=="__main__":
    cli()
