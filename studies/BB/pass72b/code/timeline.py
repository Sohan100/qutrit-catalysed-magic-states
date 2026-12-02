"""Timeline of a built pass72b PIR: layers (fan-out, CC start, CC end), catalyst cycles, colz rounds and phases.
    python timeline.py <protocol.json>"""
import json
import sys

m = json.load(open(sys.argv[1]))
print('layers (gate, r, fan-out, CC, CC end):', [(L['gate'], L['r'], L['tf'], L['t0'], L['t1']) for L in m['layers']])
print('phases:', [(q['name'], q['t0'], q['t1']) for q in m['phases'] if q['name'] != 'copy_flags'])
print('colz:', [(x['kind'][:3], x['gate'], x['r'], 'fmid' if x.get('via') else ('skip' if x.get('skipped') else x.get('t0')),
                 x['window']) for x in m.get('colz', [])])
