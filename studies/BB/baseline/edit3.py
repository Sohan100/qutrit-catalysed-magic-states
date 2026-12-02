def f(lines):
    new = ('python run_mem.py --code 72 --noise SD6 --p 1e-3 --basis X --dec bposd:osd_order=10,max_iter=10000 '
           '--tag xbasis --max-errors 100 --max-shots 1e8 --max-seconds 900 --batch 10000')
    return [new] + lines
