"""One unchanged optimization start. Imported only by fit subprocesses."""
import json
from pathlib import Path
import sys
import time
import numpy as np
from ._frozen import estimation
from .storage import atomic_json

def main():
    source,output,index=sys.argv[1:]
    payload=json.loads(Path(source).read_text(encoding='utf-8'))
    started=time.process_time()
    result=estimation.fit_start([np.asarray(x,dtype=int) for x in payload['data']],
                                'M1',int(index),deadline=payload['deadline'])
    result['_cpu_seconds']=time.process_time()-started
    atomic_json(Path(output),result)

if __name__=='__main__': main()
