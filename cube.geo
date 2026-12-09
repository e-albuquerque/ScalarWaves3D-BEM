SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 6, 6, 6};

//+ Define as superfícies físicas
Physical Surface("sup1", 13) = {6};
//+
Physical Surface("sup2", 14) = {1};
//+
Physical Surface("sup3", 15) = {5};
//+
Physical Surface("sup4", 16) = {2};
//+
Physical Surface("sup6", 17) = {4};
//+
Physical Surface("sup5", 18) = {3};

// --- CONFIGURAÇÃO PARA GERAR 1 ELEMENTO POR FACE ---
// Definimos que todas as 12 arestas (linhas de 1 a 12) terão apenas 1 divisão
// (2 nós nas extremidades)
// Transfinite Curve e Transfinite Surface restringindo cada aresta do cubo
// a possuir apenas duas divisões de nós (o que resulta em exatamente 1
// elemento de aresta por lado e, consequentemente, 1 elemento quadrático de
// 9 nós em cada uma das 6 faces).
Transfinite Curve {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12} = 4;

// Força as superfícies (de 1 a 6) a seguirem a estruturação transfinita (mapeada)
Transfinite Surface {1, 2, 3, 4, 5, 6};

Mesh.RecombineAll = 1;       // Transforma triângulos em quadriláteros
Mesh.Algorithm = 8;          // Algoritmo frontal para quadriláteros
Mesh.ElementOrder = 2;       // Segunda ordem (9 nós por elemento)
Mesh.SecondOrderLinear = 0;  // Ativa os nós centrais
