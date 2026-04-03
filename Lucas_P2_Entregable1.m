%Lucas Gulías Fernández - Método matricial para Pórtico
% Estructuras y Construcciones Industriales: P2 Entregable 1
clear;
clc; 
close all;

modEA = 1e10;
modEI = 50000;

nodos = [
    0 0;
    0 3;
    0 6;
    4 6;
    4 4;
    4 2
];

barras = [
    1 2;
    2 3;
    3 4;
    4 5;
    5 6
];

nN = size(nodos,1);
nB = size(barras,1);
gdl = 3 * nN;

K_tot = zeros(gdl, gdl);
F_tot = zeros(gdl, 1);

T_mat = cell(nB,1);
K_loc = cell(nB,1);
F_eq = cell(nB,1);

for i = 1:nB
    n1 = barras(i,1);
    n2 = barras(i,2);
    
    x1 = nodos(n1,1); y1 = nodos(n1,2);
    x2 = nodos(n2,1); y2 = nodos(n2,2);
    
    L = sqrt((x2-x1)^2 + (y2-y1)^2);
    cx = (x2-x1)/L;
    sy = (y2-y1)/L;
    
    % Matriz rigidez elemento
    k = [ modEA/L, 0, 0, -modEA/L, 0, 0;
          0, 12*modEI/L^3, 6*modEI/L^2, 0, -12*modEI/L^3, 6*modEI/L^2;
          0, 6*modEI/L^2, 4*modEI/L, 0, -6*modEI/L^2, 2*modEI/L;
         -modEA/L, 0, 0, modEA/L, 0, 0;
          0, -12*modEI/L^3, -6*modEI/L^2, 0, 12*modEI/L^3, -6*modEI/L^2;
          0, 6*modEI/L^2, 2*modEI/L, 0, -6*modEI/L^2, 4*modEI/L ];
          
    % Matriz rotacion
    T = [ cx, sy, 0, 0, 0, 0;
         -sy, cx, 0, 0, 0, 0;
          0,  0,  1, 0, 0, 0;
          0,  0,  0, cx, sy, 0;
          0,  0,  0, -sy, cx, 0;
          0,  0,  0, 0, 0, 1 ];
          
    kG = T' * k * T;
    
    idx = [(n1-1)*3+1 : n1*3, (n2-1)*3+1 : n2*3];
    K_tot(idx, idx) = K_tot(idx, idx) + kG;
    
    T_mat{i} = T;
    K_loc{i} = k;
    F_eq{i} = zeros(6,1);
end

% Cargas puntuales
F_tot((2-1)*3 + 1) = 40;
F_tot((5-1)*3 + 1) = -40;

% Carga repartida
q_val = -20;
L_viga = 4;
F_eq{3} = [0; q_val*L_viga/2; q_val*L_viga^2/12; 0; q_val*L_viga/2; -q_val*L_viga^2/12];

F_BC_G = T_mat{3}' * F_eq{3};
idx_BC = [(3-1)*3+1 : 3*3, (4-1)*3+1 : 4*3];
F_tot(idx_BC) = F_tot(idx_BC) + F_BC_G;

% Empotramientos
restringidos = [1 2 3 16 17 18];
libres = setdiff(1:gdl, restringidos);

desp = zeros(gdl, 1);
desp(libres) = K_tot(libres, libres) \ F_tot(libres);

Reac = K_tot * desp - F_tot;

disp('--- Resultados Analisis Portico 2D ---');
fprintf('u_B (m): %.8f\n', desp((3-1)*3 + 1));
fprintf('Reaccion Empotramiento A (Fx, Fy, M): %.3f, %.3f, %.3f\n', Reac(1), Reac(2), Reac(3));
fprintf('Reaccion Empotramiento D (Fx, Fy, M): %.3f, %.3f, %.3f\n', Reac(16), Reac(17), Reac(18));

fprintf('\nEsfuerzos locales por elemento:\n');
for i = 1:nB
    n1 = barras(i,1);
    n2 = barras(i,2);
    idx = [(n1-1)*3+1 : n1*3, (n2-1)*3+1 : n2*3];
    u_loc = T_mat{i} * desp(idx);
    f_loc = K_loc{i} * u_loc - F_eq{i};
    fprintf('Barra %d: [%.3f %.3f %.3f %.3f %.3f %.3f]\n', i, f_loc);
end