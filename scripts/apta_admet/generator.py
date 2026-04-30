# -*- coding: utf-8 -*-
"""
Mock 資料生成器
隨機生成 100 條長度介於 15-125mer 的 DNA 序列。
"""

import random

def generate_mock_aptamers(n=100, min_len=15, max_len=125):
    bases = ['A', 'T', 'G', 'C']
    mock_data = []
    for i in range(n):
        length = random.randint(min_len, max_len)
        seq = ''.join(random.choice(bases) for _ in range(length))
        mock_data.append({
            "id": f"mock_{i+1:03d}",
            "sequence": seq
        })
    return mock_data
