% Lucas Gulías Fernández - Script método Hardy Cross para vigas continuas
% Estructuras y Construcciones Industriales: P Entregable 1
clear
clc


% Longitudes de los vanos [m]
L = [6, 6, 6.5]; 

% Condiciones de contorno (0 = Empotrado, 1 = Apoyo simple/Articulado)
Extremo_Izq = 0; 
Extremo_Der = 1; 

MEP_izq = [-66.67, -52.50, -35.21]; 
MEP_der = [ 66.67,  52.50,  35.21]; 

% Cargas Externas para el cálculo de diagramas de Cortante y Momento
% q -> Cargas uniformemente distribuidas [kN/m] (Solo en Vano 3)
% P -> Cargas puntuales: [ID_Vano, Magnitud(kN), Posicion_X_desde_izq(m)]
q_dist = [0, 0, 10]; 
P_cargas = [         
    1, 50, 2;        % 50 kN en vano AB a x=2m
    1, 50, 4;        % 50 kN en vano AB a x=4m
    2, 70, 3         % 70 kN en vano BC a x=3m
];


N_vanos = length(L);
N_nudos = N_vanos + 1;
K = 1 ./ L; 

FD_izq = zeros(1, N_nudos);  
FD_der = zeros(1, N_nudos); 
FD_der(1) = Extremo_Izq; 
FD_izq(N_nudos) = Extremo_Der;

for i = 2:N_vanos
    Suma_K = K(i-1) + K(i);
    FD_izq(i)  = K(i-1) / Suma_K;
    FD_der(i) = K(i) / Suma_K;
end

M_izq = MEP_izq;
M_der = MEP_der;

tolerancia = 0.0001; 
cambio_max = 1; 
iteracion = 0;

while cambio_max > tolerancia
    iteracion = iteracion + 1;
    Desequilibrio = zeros(1, N_nudos);
    Dist_izq = zeros(1, N_nudos); 
    Dist_der = zeros(1, N_nudos);
    
    
    Desequilibrio(1) = M_izq(1);
    for i = 2:N_vanos
        Desequilibrio(i) = M_der(i-1) + M_izq(i);
    end
    Desequilibrio(N_nudos) = M_der(N_vanos);
    
    
    Dist_der(1) = -Desequilibrio(1) * FD_der(1);
    for i = 2:N_vanos
        Dist_izq(i)  = -Desequilibrio(i) * FD_izq(i);
        Dist_der(i) = -Desequilibrio(i) * FD_der(i);
    end
    Dist_izq(N_nudos) = -Desequilibrio(N_nudos) * FD_izq(N_nudos);
    
    
    Trans_izq_a_der = Dist_der(1:end-1) * 0.5;
    Trans_der_a_izq = Dist_izq(2:end) * 0.5;
    
    
    M_izq = M_izq + Dist_der(1:end-1) + Trans_der_a_izq;
    M_der = M_der + Dist_izq(2:end)   + Trans_izq_a_der;
    
    
    cambio_max = max(max(abs(Dist_izq)), max(abs(Dist_der)));
end

V_izq = zeros(1, N_vanos);
V_der = zeros(1, N_vanos);

for i = 1:N_vanos
    % Cortante debido a carga distr
    V_iso_I = (q_dist(i) * L(i)) / 2;
    V_iso_D = (q_dist(i) * L(i)) / 2;
    
    % cortante por cargas puntuales
    if ~isempty(P_cargas)
        cargas_vano = P_cargas(P_cargas(:,1) == i, :);
        for j = 1:size(cargas_vano, 1)
            P_mag = cargas_vano(j, 2);
            a = cargas_vano(j, 3);
            V_iso_I = V_iso_I + (P_mag * (L(i) - a)) / L(i);
            V_iso_D = V_iso_D + (P_mag * a) / L(i);
        end
    end
    
    % corrección con los momentos de Cross
    V_izq(i) = V_iso_I - (M_izq(i) + M_der(i)) / L(i);
    V_der(i) = V_iso_D + (M_izq(i) + M_der(i)) / L(i);
end

R = zeros(1, N_nudos);
R(1) = V_izq(1);
for i = 2:N_vanos
    R(i) = V_der(i-1) + V_izq(i);
end
R(end) = V_der(end);

fprintf('Lucas Gulías Fernández - Entregable 1 ECIM\n');
fprintf('Resultados Problema 3 usando el método de Cross\n');
fprintf('Iteraciones realizadas: %d\n\n', iteracion);
for v = 1:N_vanos
    fprintf('Vano %d (L=%.2fm): M_izq = %8.3f kN*m | M_der = %8.3f kN*m\n', ...
            v, L(v), M_izq(v), M_der(v));
end

fprintf('\n Reacciones en los apoyos (kN)\n');
for i = 1:N_nudos
    fprintf('R_Nudo_%d = %8.3f kN\n', i, R(i));
end

Total_Carga = sum(q_dist .* L) + sum(P_cargas(:,2));
fprintf('Comprobación Estática (Suma Fy): %.2f kN (Esperado: %.2f kN)\n\n', sum(R), Total_Carga);


X_plot = []; V_plot = []; M_plot = []; global_x = 0;

for i = 1:N_vanos
    x = linspace(0, L(i), 100);
    
    
    v_span = V_izq(i) - q_dist(i) * x;
    m_span = M_izq(i) + V_izq(i) * x - q_dist(i) * (x.^2) / 2;
    
    
    cargas_vano = P_cargas(P_cargas(:,1) == i, :);
    for j = 1:size(cargas_vano, 1)
        P_mag = cargas_vano(j, 2);
        a = cargas_vano(j, 3);
        
        
        v_span = v_span - P_mag * (x > a);
        m_span = m_span - P_mag * max(0, x - a);
    end
    
    
    X_plot = [X_plot, x + global_x];
    V_plot = [V_plot, v_span];
    M_plot = [M_plot, m_span]; 
    global_x = global_x + L(i);
end
figure('Name', 'Diagramas de Esfuerzos Problema 3', 'Color', 'black');

% diagrama cortante
subplot(2,1,1);
plot(X_plot, V_plot, 'g-', 'LineWidth', 2); hold on;
fill([X_plot, fliplr(X_plot)], [V_plot, zeros(size(V_plot))], 'g', 'FaceAlpha', 0.1);
plot([0 global_x], [0 0], 'k-', 'LineWidth', 1);
title('Diagrama de Esfuerzos Cortantes (V)', 'FontSize', 15);
xlabel('Posición en la viga (m)', 'FontSize',12);
ylabel('Cortante (kN)', 'FontSize',12);
grid on;

% diagrama momento flector
subplot(2,1,2);
plot(X_plot, M_plot, 'magenta-', 'LineWidth', 2); hold on;
fill([X_plot, fliplr(X_plot)], [M_plot, zeros(size(M_plot))], 'magenta', 'FaceAlpha', 0.1);
plot([0 global_x], [0 0], 'k-', 'LineWidth', 1);
set(gca, 'YDir', 'reverse'); % momento + hacia abajo
title('Diagrama de Momentos Flectores (M)', 'FontSize', 15);
xlabel('Posición en la viga (m)', 'FontSize',12);
ylabel('Momento (kN·m)', 'FontSize',12);
grid on;