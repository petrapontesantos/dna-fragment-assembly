# -*- coding: utf-8 -*-
"""
Created on Wed Jun 14 14:35:01 2023

@author: User
"""

class DNAseq:

    def __init__(self):
        self.sequence = []

    def DNAshow(self):
        return self.sequence

    def DNAadd(self, c):
        if c in [0, 1, 2, 3]:
            self.sequence.append(c)
        else:
             print("os fragmentos têm carcteres inválidos")

    def DNAlen(self):
        return len(self.sequence)

    def DNApos(self, i):
        return self.sequence[i]

    def DNAoverlay(self, w):
        n = len(w)
        max_suffix_length = 0
        for i in range(1, n + 1):  # Adjusted the range to include n
            prefix = w[:i]
            suffix = self.sequence[-i:]
            if prefix == suffix:
                max_suffix_length = i
        return max_suffix_length

    def DNAoccursQ(self, w):
        n = len(w)
        seq_length = len(self.sequence)
        if n > seq_length:
            return False
        for i in range(seq_length - n + 1):
            if self.sequence[i:i + n] == w:
                return True
        return False

    def DNAprefix(self, n):
        if n <= len(self.sequence):
            return self.sequence[:n]
        else:
            return self.sequence

    def DNAsuffix(self, n):
        if n <= len(self.sequence):
            return self.sequence[-n:]
        else:
            return self.sequence

    def DNAconcat(self, w):
        self.sequence.extend(w)

    def DNAreverse(self):
        self.sequence = self.sequence[::-1]
