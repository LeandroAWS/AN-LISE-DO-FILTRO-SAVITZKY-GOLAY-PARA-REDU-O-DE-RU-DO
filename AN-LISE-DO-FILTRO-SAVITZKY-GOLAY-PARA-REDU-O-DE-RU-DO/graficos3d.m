% Carrega os dados (assumindo que você já executou a simulação e salvou os dados)
load('tve_results_mean_only.mat');  % ou 'tve_summary.csv' se você preferir importar via readtable()

% Converte struct para tabela se necessário
if ~exist('T', 'var')
    T = struct2table(results);
end

% Fixa os parâmetros SNR e A
SNR_fixed = 30;
A_fixed = 0.02;

% Filtra a tabela
T_filtered = T(T.SNR == SNR_fixed & abs(T.A - A_fixed) < 1e-6, :);

% Obtem valores únicos
F_values = unique(T_filtered.F);
Nppc_values = unique(T_filtered.Nppc);
M_values = unique(T_filtered.M);

% Cria gráfico 3D para cada F
figure;
hold on;
colors = lines(length(F_values));  % cores distintas

for i = 1:length(F_values)
    F_val = F_values(i);
    T_sub = T_filtered(T_filtered.F == F_val, :);
    
    % Cria matriz Z (TVE_mean) com linhas = Nppc, colunas = M
    Z = NaN(length(Nppc_values), length(M_values));
    
    for r = 1:height(T_sub)
        row = find(Nppc_values == T_sub.Nppc(r));
        col = find(M_values == T_sub.M(r));
        Z(row, col) = T_sub.TVE_mean(r);
    end
    
    % Plota superfície
    [X, Y] = meshgrid(M_values, Nppc_values);
    surf(X, Y, Z, 'DisplayName', sprintf('F = %d', F_val), ...
        'FaceAlpha', 0.7, 'EdgeColor', 'none', 'FaceColor', colors(i,:));
end

xlabel('M (grau do polinômio)');
ylabel('Nppc');
zlabel('TVE médio (%)');
title(sprintf('TVE Médio para SNR = %d, A = %.2f', SNR_fixed, A_fixed));
legend show;
grid on;
view(135, 25);  % Ângulo de visualização 3D
