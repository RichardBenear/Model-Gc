"""EX-GC147 Stage 0 compute ledger: every Stage 0 job appends its CPU seconds here (cap 4 core-h, stop 3.6)."""
import json, time, platform
from pathlib import Path
LED = Path(__file__).resolve().parents[1] / 'results/EX-GC147/stage0/ledger.jsonl'


def add(tag, cpu_s, **kw):
    LED.parent.mkdir(parents=True, exist_ok=True)
    with open(LED, 'a') as f: f.write(json.dumps(dict(tag=tag, cpu_s=cpu_s, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), platform=platform.platform(), **kw)) + '\n')


def used_h():
    if not LED.exists(): return 0.0
    return sum(json.loads(l)['cpu_s'] for l in LED.read_text().splitlines() if l.strip()) / 3600
