def f(lines):
    i = next(k for k, l in enumerate(lines) if 'circuit_distance.py 144' in l)
    return lines[:i] + ['python circuit_distance.py 72 6 --trials 60',
                        'timeout 900 python circuit_distance.py 72 6 --trials 5 --stim 3,6 > logs/stim_search72.log 2>&1'] + lines[i:]
