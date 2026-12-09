"""Exact full KMB reconstruction, pinned research delta.
Original circuit builder Syed Asad Ali, Apache-2.0.
No score or adoption claim.
"""
import base64,zlib,struct,json,hashlib,sys
from pathlib import Path
PARENT="f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4"
CHILD="84ef7ba568a4b0a841ec409d1e94a3deca3cb3cc4d812bbc84b2a6b34df7f56d"
DELTA="eNq1WMtu3DAM/BefdRBJSbbyK8YeArS3IA2S9FTk3ytrK69tDTcmFr0sjMGA4nMo7fxn+Ph8fv8cnnKQ5Iafrz/KZyLvhl9vH8PTPIu42TsJF/f6++Wl/lxcRQmiAtEA0RGiE0SZMRyxF73LFELBGxhG0al3DCtuTIb4giFvOMdeQyO0AFCGqEA0QHTCpylOYBuUsHPYOx6x0/hIwYF7xzDNCGWIRogmiGZ8GjZckgRhfCDhE2nEoSgRSgcXA3OPFVAWPxzl3QAhtmL4jhuK01qI0ZQ+NlQmGSrOhk7CXae0qNLQSvsrw6KMljaI3jDjwaAdbNAk/5+UKlr0C7tG0ZTkjCNRpBjbZkUb89meoTqzZ5cHP7zM8QrMeK0pNwrsBWEjjJcji2mf57P3hzaxQC87LPmql4fbBqIqVu9dTLIpPrHkTsm0VhdvKPn08F2IT96FtMbXdDWb5i9aZltRAk03okWTJoPYPS7ZSzcTzinhXYXgcn+IsEdJ2WwEU43YpeqkpJogTMp6JAhDNmMY5yRD8gS52LsIUeyy4NwpKOEljVIBuThi33GX0dxjly+3PkGJptI41zdo+R5p9whFK64+6RoYxZtvUE2p12vtzQhgh7wIuCuNyR6kPGDY93B9iTrxsOmZALsYYSw7Hl+zwZGKbcS+ald35JW9JmvLng7sbWGZErU/F8p3kdZW2PqyKLq3vYCW0vtaGqq75AAr+lnZSyHpFP2f3JI/O6f5wN2FxzWka3icBIRHt+wQp9QcJt/h7eHDIL5SQDpHb/ERlCdFtfbsXYRCY24RCk25j3CzNqgw1gipw7+roJyitwgZLkzCe5T0FpUYxzXCmMY+QtnUSuItQu7w72oYTtFbhHJ+8/CBffm6/AVymPes"
def rebuild(raw):
    assert hashlib.sha256(raw).hexdigest()==PARENT
    fmt=struct.Struct("<4I9Q")
    h=list(fmt.unpack_from(raw,16));p=16+fmt.size
    sections=[]
    while p<len(raw):
        t,n=struct.unpack_from("<QQ",raw,p);p+=16
        sections.append((t,raw[p:p+n]));p+=n
    cols=dict(sections)
    wires={0:(),1:(7,),2:(5,6),3:(2,3,4)}
    its={i:iter(struct.iter_unpack("<I",cols[i])) for i in range(2,10)}
    ops=[]
    for k in cols[1]:
        w=[next(its[i])[0] for i in wires[(k>>4)&3]]
        m=next(its[8])[0] if k&64 else None
        c=next(its[9])[0] if k&128 else None
        ops.append([k,w,m,c])
    assert h[1]==36 and len(ops)==34975
    for patch in reversed(json.loads(zlib.decompress(base64.b64decode(DELTA)))):
        ops[patch["start"]:patch["end"]]=patch["ops"]
    out={i:bytearray() for i in range(1,10)}
    for k,w,m,c in ops:
        out[1].append(k)
        for i,v in zip(wires[(k>>4)&3],w):out[i]+=struct.pack("<I",v)
        if k&64:out[8]+=struct.pack("<I",m)
        if k&128:out[9]+=struct.pack("<I",c)
    h[4]=len(ops)
    for i,j in [(5,2),(6,5),(7,7),(8,8),(9,9)]:h[i]=len(out[j])//4
    data=raw[:16]+fmt.pack(*h)
    for t,s in sections:
        s=out.get(t,s);data+=struct.pack("<QQ",t,len(s))+s
    assert hashlib.sha256(data).hexdigest()==CHILD
    return data
if __name__=="__main__":
    Path(sys.argv[2]).write_bytes(rebuild(Path(sys.argv[1]).read_bytes()))
