# -*- coding: utf-8 -*-
"""
Created on Tue Jun  6 11:55:06 2023

@author: User
"""

class Graph:
    def __init__(self, n):
        self.n = n
        self.adj_matrix = [[0] * n for _ in range(n)]
    
    def GRshow(self):
        return self.adj_matrix

    def GRadd(self, i, j, p):
        self.adj_matrix[i][j] = p

    def GRadjQ(self, i, j):
        return self.adj_matrix[i][j] > 0

    def GRadj(self, i):
        adj_nodes = []
        weights = []
        for j in range(self.n):
            if self.adj_matrix[i][j] > 0:
                adj_nodes.append(j)
                weights.append(self.adj_matrix[i][j])
        return adj_nodes, weights

    def GRindegree(self, i):
        max_weight = 0
        for j in range(self.n):
            if self.adj_matrix[j][i] > max_weight:
                max_weight = self.adj_matrix[j][i]
        return max_weight

    def GRnnodes(self):
        return self.n
    
    def GRweight(self, i, j):
        return self.adj_matrix[i][j]
