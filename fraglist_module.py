# -*- coding: utf-8 -*-
"""
Created on Wed Jun 14 14:40:11 2023

@author: User
"""


class FragList:
    def __init__(self):
        self.fragments = []
    
    def FLshow(self):
        return self.fragments

    def FLadd(self, w):
        return self.fragments.append(w)

    def FLpurge(self):
        """Remove duplicated fragments and fragments contained in another one."""
        def contained(small, big):
            n = len(small)
            return any(big[i:i + n] == small for i in range(len(big) - n + 1))

        cleaned = []
        for w in sorted(self.fragments, key=len, reverse=True):
            if not any(contained(w, v) for v in cleaned):
                cleaned.append(w)
        self.fragments = cleaned
        return self.fragments

    def FLlen(self):
        return len(self.fragments)

    def FLpos(self, i):
        return self.fragments[i]
