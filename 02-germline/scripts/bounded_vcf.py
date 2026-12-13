"""Temporary sparse mirror of specified Tabix windows. Never use as a whole VCF."""
import gzip,io,re,struct,time
from pathlib import Path
import requests

def window_cache(url, chrom, regions, file):
    sess=requests.Session()
    def getrange(a,b):
        for attempt in range(4):
            try:
                r=sess.get(url,headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},timeout=60);r.raise_for_status()
                m=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers.get('Content-Range','')); assert r.status_code==206 and m
                start,end,total=map(int,m.groups());assert start==a and end==min(b,total-1) and len(r.content)==end-start+1
                return r.content,total
            except (requests.RequestException,AssertionError):
                if attempt==3:raise
                time.sleep(1+attempt)
    rr=sess.get(url+'.tbi',timeout=60);rr.raise_for_status();idx=rr.content;z=io.BytesIO(gzip.decompress(idx));assert z.read(4)==b'TBI\1'
    i32=lambda:struct.unpack('<i',z.read(4))[0]
    n=i32();z.read(24);names=z.read(i32()).split(b'\0')[:n];lin=None
    for name in names:
        for _ in range(i32()):z.read(4);chunks=i32();z.seek(chunks*16,1)
        k=i32();entries=struct.unpack(f'<{k}Q',z.read(8*k))
        if name.decode()==str(chrom):lin=entries;break
    assert lin
    head,size=getrange(0,1024*1024-1);file=Path(file)
    with file.open('wb') as h:
        h.truncate(size);h.write(head)
        spans=[(size-65536,size-1)]
        for a,b in regions:
            left=max(0,((a-1)>>14)-6);right=min(len(lin)-1,((b-1)>>14)+6)
            while left>0 and not lin[left]:left-=1
            while right<len(lin)-1 and not lin[right]:right+=1
            lo=lin[left]>>16;hi=(lin[right]>>16)+2*65536 if lin[right] else size-1
            spans.append((lo,min(size-1,hi)))
        for lo,hi in spans:
            assert 0<=lo<=hi<size
            for a in range(lo,hi+1,2**20):
                chunk,_=getrange(a,min(hi,a+2**20-1));h.seek(a);h.write(chunk)
    Path(str(file)+'.tbi').write_bytes(idx)
