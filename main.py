# -*- coding: utf-8 -*-



import math
from dna_module1 import DNAseq
from graph_module import Graph
from fraglist_module import FragList
from subset_index import genallindex, inverselist, convipl, convlpi




import json #para ler

def read_fragment_list(file): #recebe como argumento o arquivo JSON 
    fragments = FragList() #lista vazia da classe Fraglist
    with open(file, 'r') as f: #abre
        content = json.load(f) #carrega o conteúdo
        for fragment_values in content: #itera sobre os valores (fragmentos)
            fragments.FLadd(fragment_values) #adiciona à lista criada no início
    return fragments


def purge_fragments(fragments):
    fragments.FLpurge() #retira fragmentos duplicados, ou incluídos noutros
    return fragments




def create_graph(fragments):
    graph = Graph(fragments.FLlen()) #Cria um grafo de tamanho [[0] * n for _ in range(n)]
    for i in range(fragments.FLlen()):
        fragment_i = DNAseq() #cria n listas da classe DNAseq
        for elem in fragments.FLpos(i): 
            fragment_i.DNAadd(elem) #adiciona os elementos do fragmento à respetiva lista
        for j in range(fragments.FLlen()):
            fragment_j = fragments.FLpos(j) #faz o mesmo mas agora o fragmento_j não faz parte da classe DNAseq
            if i != j:
                overlay = fragment_i.DNAoverlay(fragment_j) #calcula a sobreposição
                if overlay > 0:
                    graph.GRadd(i, j, overlay) #se for maior que 0, adiciona ao grafo o valor, na posição i,j
            else:
                    graph.GRadd(i,j,0)
    return graph



import math

def calculate_table(graph):
    n = graph.GRnnodes() #número de fragmentos=número de nós
    V = list(range(n)) #lista de índices que representam os fragmentos
    T = [[[float('-inf'), None]] * n for _ in range(2**n - 1)] #Cria a tabela
    l = genallindex(n) #lista com o número que natural que, em binário, representa os conjuntos
    c = inverselist(l) #lista onde índices-->números e números-->índices, assim sabemos a que índice corresponde um número que represente um conjunto binário

    for v in V:
        T[v][v] = [0, None] #de um vértice para o próprio
    
    for u in V: #Para todos os subconjuntos de tamanho 1
        for v in V:
            if u != v:
                weight = graph.GRweight(u, v)
                T[u][v] = [weight, u] 
    
    subset_start_idx = 0
    for size in range(2, n): #Para todos os subconjuntos com 2 ou mais fragmentos
        subsets = math.comb(n, size) #número de linhas da tabela para cada subconjuntos com nº de vértices=size
        subset_start_idx += math.comb(n, size-1) #soma dos índices dos subconjutos anteriores para saber a linha da tabela onde começa o subconjunto atual
        
        for subset_decimal in range(subset_start_idx, subsets + subset_start_idx): #subset_decimal com valores iguais aos índices das linhas dos subconjuntos de tamanho size
            subset_binary = convipl(l, subset_decimal, n) #passar o índice para binário
            
            for v in V:
                if subset_binary[v] == 1: #se v está nesse conjunto binário fazemos um subconjunto sem v
                    subset_x = subset_binary[:v] + [0] + subset_binary[v + 1:]
                    subset_minus_v = convlpi(c, subset_x) #passar para o índice da tabela
                    
                    for u in V:
                        
                        if u != v and subset_binary[u] == 0: #para u que não está no subconjunto
                            subset_u = subset_x[:u] + [1] + subset_x[u+1:] #adicionamos u
                            subset_u2 = convlpi(c, subset_u) #passar para índice da tabela
                            max_weight = T[subset_u2][v][0] #definir peso máximo 
                            max_weight_vertex =T[subset_u2][v][1] #e o vértice o que está lá no momento
                            
                            if T[subset_minus_v][u][0] + graph.GRweight(u, v) > max_weight: #se o peso calculado do inicial com u + peso de u para v for maior
                                max_weight = T[subset_minus_v][u][0] + graph.GRweight(u, v)
                                max_weight_vertex = u
                                T[subset_u2][v] = [max_weight, max_weight_vertex] #atualizar peso e vértice anterior
    return T

def find_hamiltonian_path_from_table(T): 
    n = len(T[0]) #uma linha tem n colunas
    path = []
    maior_valor = 0
    final_vertex = 0
    final_subset = 0
    l = genallindex(n) #lista com o número que natural que, em binário, representa os conjuntos
    c = inverselist(l) #lista onde índices-->números e números-->índices, assim sabemos a que índice corresponde um número que represente um conjunto binário

    for u in range( 2**n-n-2, 2 ** n - 1): #apenas linhas onde o caminho irá ter n vértices, descartamos os caminhos mais pequenos
        for v in range(n): #colunas da tabela
            if T[u][v][0] > maior_valor: #procuramos o maior valorindo atualizando o mesmo
                maior_valor = T[u][v][0]
                final_vertex = v
                final_subset = u #atualizamos também o subconjunto da linha e o fragmento da coluna (último no caminho)
    path.append(final_vertex)  #colocamos o vértice final (da coluna) que corresponde ao conjunto de maior peso

    while len(path) < n:
        previous_vertex = T[final_subset][final_vertex][1]
        if previous_vertex is not None:
            path.append(previous_vertex) 
            final_subset= convipl(l, final_subset,n) #conjunto binário
            final_subset[previous_vertex]=0 #tirar o vértice anterior
            final_subset = convlpi(c, final_subset) #passar para o próximo índice da linha da tabela
            final_vertex = previous_vertex #vai ser a próxima coluna da tabela
    max_weight = maior_valor
    return path[::-1], max_weight #inverter caminho


def reassemble_dna(T, fragments, path):
    dna_chain = DNAseq() #sequência da classe DNAseq
    for i in range(len(path)): 
        fragment = fragments.FLpos(path[i]) #para cada número em path, vamos ver qual é o fragmento correspondente da lista
        if i == 0:
            dna_chain.DNAconcat(fragment) #se for o primeiro fragmento, adicionamos apenas
        else:
            previous_fragment=path[i-1]
            current_fragment= path[i]
            overlay = T[previous_fragment][current_fragment][0]
            dna_chain.DNAconcat(fragment[overlay:])  # para os restantes, retiramos o prefixo que é sufixo do anterior
    return dna_chain





def _main_(file):
    filename = file
    fragments = read_fragment_list(filename)
    fragments = purge_fragments(fragments)
    graph = create_graph(fragments)
    table = calculate_table(graph)
    path, max_weight = find_hamiltonian_path_from_table(table)
    dna_chain = reassemble_dna(table, fragments, path)
    print("O caminho é : " + str(path))
    print("O peso máximo encontrado foi: " + str(max_weight))
    print("A cadeia de DNA reconstituída é: " + str(dna_chain.DNAshow()))


if __name__ == "__main__":
    import sys
    _main_(sys.argv[1] if len(sys.argv) > 1 else "example_fragments.txt")
