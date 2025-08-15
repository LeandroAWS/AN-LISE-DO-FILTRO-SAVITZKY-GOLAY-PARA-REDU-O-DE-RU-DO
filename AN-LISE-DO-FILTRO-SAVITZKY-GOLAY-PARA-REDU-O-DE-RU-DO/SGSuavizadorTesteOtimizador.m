% Otimização do Filtro SG para Nppc = 64
clear all; close all; clc;

% Parâmetros fixos
Nppc = 64;  % Número de pontos por ciclo (fixo)
Fs = Nppc * 60;  % Frequência de amostragem
N = 12 * Nppc;  % Número total de amostras
t = (0:N-1) / Fs;

% Sinal original sem ruído
x = (cos(2*pi*60*t) + 0.08*cos(2*pi*60*15*t+pi/4) + 0.05*cos(2*pi*60*50*t+pi/3))';

% Adição de ruído ao sinal
SNR = 20;
xn = awgn(x, SNR);

% Faixa de parâmetros a serem testados
ordens = 1:6;  % Ordens do polinômio a serem testadas
janelas = 5:2:15;  % Apenas números ímpares e maiores que a ordem

% Inicializa variáveis para armazenar os melhores resultados
melhor_MSE = inf;
melhor_ordem = 0;
melhor_janela = 0;
melhor_y = [];

% Loop para encontrar o melhor filtro SG
for ordem = ordens
    for janela = janelas
        if janela > ordem  % Garante que a janela seja maior que a ordem
            % Coeficientes do filtro SG
            [b, ~] = sgolay(ordem, janela);
            b = b(:, ceil(janela/2));  % Pegando a coluna central (equivalente ao filtro)

            % Aplicação do filtro ao sinal ruidoso
            y = filtfilt(b, 1, xn);  % Filtro SG

            % Cálculo do erro médio quadrático (MSE)
            MSE = mean((x - y).^2);

            % Atualiza se for o melhor filtro encontrado
            if MSE < melhor_MSE
                melhor_MSE = MSE;
                melhor_ordem = ordem;
                melhor_janela = janela;
                melhor_y = y;
            end
        end
    end
end

% Exibe os melhores parâmetros encontrados
fprintf('Melhor filtro SG encontrado: Ordem = %d, Janela = %d, MSE = %.6f\n', ...
    melhor_ordem, melhor_janela, melhor_MSE);

% Plot dos resultados
figure;
subplot(3,1,1);
plot(t, x, 'g');
title('Sinal Original (Sem Ruído)');
xlabel('Tempo (s)'); ylabel('Amplitude');

subplot(3,1,2);
plot(t, xn, 'r');
title('Sinal com Ruído');
xlabel('Tempo (s)'); ylabel('Amplitude');

subplot(3,1,3);
plot(t, melhor_y, 'k');
title(sprintf('Sinal Filtrado com SG (Ordem = %d, Janela = %d)', melhor_ordem, melhor_janela));
xlabel('Tempo (s)'); ylabel('Amplitude');

legend('Filtrado');


