"""Sum model token usage from a Claude Code session transcript (.jsonl).

usage: python resources/token_usage.py TRANSCRIPT.jsonl [...]

Each assistant message in the transcript carries the API `usage` block.
Messages are de-duplicated by message id (streamed messages appear more than
once).  Prints a JSON summary; nothing from the transcript text is copied.
"""
import json, sys
from collections import defaultdict

seen, tot, models = set(), defaultdict(int), defaultdict(int)
first = last = None
for path in sys.argv[1:]:
    for line in open(path):
        try:
            r = json.loads(line)
        except ValueError:
            continue
        ts = r.get("timestamp")
        if ts:
            first = first or ts
            last = ts
        m = r.get("message") or {}
        u = m.get("usage")
        if r.get("type") != "assistant" or not u or m.get("id") in seen:
            continue
        seen.add(m.get("id"))
        models[m.get("model", "?")] += 1
        for k in ("input_tokens", "output_tokens", "cache_creation_input_tokens",
                  "cache_read_input_tokens"):
            tot[k] += u.get(k) or 0
print(json.dumps({"assistant_messages": len(seen), "models": dict(models),
                  "first_timestamp": first, "last_timestamp": last, **tot}, indent=1))
