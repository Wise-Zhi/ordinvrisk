"""Finite Windows atomic-write retries; monitor failures are nonfatal."""
import json
import logging
import os
from pathlib import Path
import threading
import time
import uuid

_lock=threading.RLock()
RETRIES=0

def atomic_json(path,value,*,monitor=False):
    global RETRIES
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.'+uuid.uuid4().hex+'.tmp')
    with _lock:
        try:
            temp.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
            for attempt in range(7):
                try:
                    os.replace(temp,path)
                    return True
                except PermissionError:
                    RETRIES+=1
                    logging.getLogger(__name__).warning('atomic PermissionError path=%s attempt=%s cumulative_retries=%s',path,attempt+1,RETRIES)
                    if attempt==6: raise
                    time.sleep(.02*2**attempt)
        except OSError:
            if monitor: return False
            raise
