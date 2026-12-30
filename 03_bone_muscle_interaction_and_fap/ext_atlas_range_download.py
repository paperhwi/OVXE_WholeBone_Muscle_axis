"""Download large public archives by validated byte ranges."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import sys
import time

import requests

def download_ranges(url, out, size, block=8*1024*1024):
    if out.exists() and out.stat().st_size==size:
        return
    stage=out.with_suffix(".ranges")
    with stage.open("wb") as handle:
        handle.truncate(size)
    def fetch(start):
        end=min(start+block,size)-1
        for delay in (.5,1,2,4):
            try:
                reply=requests.get(url,headers={"Range":f"bytes={start}-{end}"},timeout=(15,35))
                assert reply.status_code==206 and reply.headers["Content-Range"]==f"bytes {start}-{end}/{size}"
                content=reply.content
                assert len(content)==end-start+1
                return start,content
            except (AssertionError,requests.RequestException) as e:
                err=e
                time.sleep(delay)
        raise RuntimeError(start) from err
    with ThreadPoolExecutor(12) as pool, stage.open("r+b") as handle:
        requests_futures=[pool.submit(fetch,i) for i in range(0,size,block)]
        for f in as_completed(requests_futures):
            start,data=f.result()
            handle.seek(start)
            handle.write(data)
            print(start,len(data),flush=True)
    stage.replace(out)

if __name__=="__main__":
    download_ranges(sys.argv[1],Path(sys.argv[2]),int(sys.argv[3]))
