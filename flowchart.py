# Código corrigido com nós de arquivo distintos e legenda atualizada
import graphviz

# Cria um grafo direcionado (Digraph) com layout da Esquerda para a Direita (LR)
dot = graphviz.Digraph(comment='Flowchart Elastodynamics', format='png')
dot.attr(rankdir='LR', compound='true')

# Atributos visuais padrão
node_attr = {'shape': 'box', 'style': 'filled,rounded', 'fillcolor': '#d4edda', 'color': '#c3e6cb', 'fontname': 'sans-serif'}
circle_attr = {'shape': 'circle', 'width': '0.15', 'style': 'filled', 'fillcolor': '#e8e8ff', 'color': '#c3c6d8', 'label': ''}
oval_attr = {'shape': 'ellipse', 'style': 'filled', 'fillcolor': '#e8e8ff', 'color': '#c3c6d8', 'fontname': 'sans-serif'}
# Novo estilo para arquivos de entrada/saída (formato de paralelogramo para dados/arquivos)
file_attr = {'shape': 'parallelogram', 'style': 'filled', 'fillcolor': '#fff3cd', 'color': '#ffeeba', 'fontname': 'sans-serif'}

# Nós externos ao programa principal
dot.node('AA', 'BEGIN', **oval_attr)
dot.node('G', 'END', **oval_attr)

# Criando um Subgrafo (Cluster) para representar o MAIN PROGRAM como um contêiner
with dot.subgraph(name='cluster_main') as c:
    # Estilo do contêiner do MAIN PROGRAM
    c.attr(label='MAIN PROGRAM', fontname='sans-serif', style='dashed,rounded', color='gray', bgcolor='#fafafa')

    # Nós internos
    c.node('preIN', **circle_attr)
    c.node('B', 'INPUT', **node_attr)
    c.node('BB', 'INPUT FILE', **file_attr)
    c.node('C', 'GHMAT', **node_attr)
    c.node('D', 'SOLVER', **node_attr)
    c.node('E', 'INTER', **node_attr)
    c.node('F', 'OUTPUT', **node_attr)
    c.node('FF', 'OUTPUT FILE', **file_attr)
    c.node('postOUT', **circle_attr)

    # Conexões internas do MAIN PROGRAM
    c.edge('preIN', 'B')
    c.edge('B', 'C')
    c.edge('C', 'D')
    c.edge('D', 'E')
    c.edge('E', 'F')
    c.edge('F', 'postOUT')
    c.edge('BB', 'B')
    c.edge('F','FF')

    # Aresta de retorno (loop de frequência)
    c.edge('postOUT', 'preIN', label='NEW FREQUENCY', fontname='sans-serif', fontsize='10')

# Conectando o BEGIN ao início do programa principal e o fim ao END
dot.edge('AA', 'preIN', lhead='cluster_main')
dot.edge('postOUT', 'G', ltail='cluster_main')

# Criando o Subgrafo para a Legenda
with dot.subgraph(name='cluster_legend') as leg:
    leg.attr(label='Legend', fontname='sans-serif', color='black', style='solid', bgcolor='#ffffff')
    leg.node('leg_se', 'Start / End', **oval_attr)
    leg.node('leg_sub', 'Subroutine', **node_attr)
    leg.node('leg_file', 'Data / File', **file_attr)
    # Arestas invisíveis para alinhar horizontalmente ou verticalmente na legenda
    leg.edge('leg_se', 'leg_sub', style='invis')
    leg.edge('leg_sub', 'leg_file', style='invis')

dot.render('diagrama_graphviz', format='png', cleanup=True)
print("O diagrama foi exportado com sucesso como 'diagrama_graphviz.png'!")
