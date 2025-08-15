function TESTESG(Nppc, M, F, SNR, A)
   
    close all
    Fs = Nppc * 60;
    N = 12 * Nppc;
    t = (0:N-1)/Fs;
    x = (cos(2*pi*60*t) + A*cos(2*pi*60*15*t + pi/4) + A*cos(2*pi*60*50*t + pi/3))';
    xn = awgn(x, SNR);

    if mod(F, 2) == 0 || F <= M || F >= N
        error('O tamanho da janela F deve ser ímpar, maior que M e menor que N.');
    end

    % Coeficientes do filtro SG
    [b, ~] = sgolay(M, F);
    center_idx = (F + 1) / 2; 
    b_center = b(center_idx, :); % Linha central de b para suavização

    % Parte central (convolução normal)
    ycenter = conv(xn, b((F+1)/2, :), 'valid');

    ybegin = b(end:-1:(F+3)/2, :) * xn(F:-1:1);
    yend = b((F-1)/2:-1:1, :) * xn(end:-1:end-(F-1));


    % Concatenar bordas + centro
    y = [ybegin; ycenter; yend];

    % Filtragem de referência com sgolayfilt
    y_ref = sgolayfilt(xn, M, F);

    % Diagnóstico
    % disp('Coeficientes do filtro SG (linha central de b):');
    % disp(b_center);
    % disp('Diferença máxima entre filtragem manual e referência:');
    % diff_max = max(abs(y - y_ref));
    % disp(diff_max);

    % Verificar os primeiros e últimos valores de y e y_ref
    % disp('Primeiros 5 valores de y:');
    % disp(y(1:5)');
    % disp('Primeiros 5 valores de y_ref:');
    % disp(y_ref(1:5)');
    % 
    % disp('Últimos 5 valores de y:');
    % disp(y(end-4:end)');
    % disp('Últimos 5 valores de y_ref:');
    % disp(y_ref(end-4:end)');

    % FFTs normalizadas
    X_fft = (fft(x)) / N;
    Y_fft = (fft(y)) / N;

    figure
    stem(abs(X_fft))
    hold on
    stem(abs(Y_fft))
    legend('original','SG')
    % TVE
    valid_indices = abs(X_fft) > 1e-6;
    TVE = zeros(size(X_fft));
    TVE(valid_indices) = abs(X_fft(valid_indices) - Y_fft(valid_indices)) ./ abs(X_fft(valid_indices)) * 100;

    figure()
    stem(TVE)
    % Exibir TVE
    disp('--- TVE considerando o sinal inteiro ---');
    disp('Erro TVE médio (%):');
    disp(mean(TVE(valid_indices)));
    disp('Erro TVE máximo (%):');
    disp(max(TVE(valid_indices)));

    % % Visualização
    % figure;
    % subplot(2,1,1);
    % plot(t, x, 'b', t, xn, 'r', t, y, 'k', t, y_ref, 'g--');
    % legend('Original', 'Ruidoso', 'Filtrado Manual', 'Filtrado Ref');
    % xlabel('Tempo (s)'); ylabel('Amplitude');
    % title('Comparação dos Sinais');
    % 
    % subplot(2,1,2);
    % plot(t, y - y_ref, 'm');
    % title('Diferença: Manual vs Referência');
    % xlabel('Tempo (s)'); ylabel('Erro');
end
