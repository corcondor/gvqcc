# Stop aligning nodes 7 and 8 (aligned costs more than unaligned there).  Three coupled edits.
PATCHES = [
    ('jet', 'runs/20261119T020000Z-dqi-peak/build_seed_repair.py',
     "'7,8,9,10,11,12,13,14,15,16' if rank62", "'9,10,11,12,13,14,15,16' if rank62", 1),
    ('code', 'confluent_ext.py',
     "ALIGNED = (7, 8, 9, 10, 11, 12, 13, 14, 15, 16)", "ALIGNED = (9, 10, 11, 12, 13, 14, 15, 16)", 1),
    ('jet', 'runs/20261119T020000Z-dqi-peak/source_fusion_native.py', "if a>=7:", "if a>=9:", 1),
    ('jet', 'runs/20261119T020000Z-dqi-peak/source_fusion_native.py', " and a==7)", " and a==9)", 1),
]
