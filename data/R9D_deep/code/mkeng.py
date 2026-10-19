# engine.json stand-in for a census tag (agent R9D_deep): g8.py reads n_total from <tag>.engine.json
import sys, json
tag = sys.argv[1]
n = sum(1 for _ in open(tag + '.jsonl'))
json.dump({'agg': {'shots': n}}, open(tag + '.engine.json', 'w'))
print(n)
