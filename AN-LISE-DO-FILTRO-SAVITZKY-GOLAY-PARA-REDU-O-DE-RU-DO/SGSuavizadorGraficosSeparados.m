% filtro suavizador SG - smooth
clear all
close all
b=[-2  3  6  7  6  3 -2]'/21;    % filtro SG
figure
freqz(b,1)

Nppc=256;
Fs=Nppc*60;
N=12*Nppc;          % num total de dados

t=(0:N-1)/Fs;
x=(cos(2*pi*60*t)+0.08*cos(2*pi*60*15*t+pi/4)+ 0.05*cos(2*pi*60*50*t+pi/3))';
SNR=20;
xn=awgn(x,SNR);

xbuf=xn(1:7);
y = zeros(size(xn)); % Inicializa y para evitar valores indefinidos

for n=4:N-4
    y(n)=b'*xbuf;
    xbuf=[xbuf(2:7);xn(4+n)];
end

bd=[1];
xd=filter(bd,1,x);

% 🔹 Criar um novo gráfico com três subplots 🔹
figure

% 📌 Primeiro subplot: Sinal desejado
subplot(3,1,1)
plot(t, xd, 'b')
title('Sinal Desejado')
xlabel('Tempo (s)')
ylabel('Amplitude')
grid on

% 📌 Segundo subplot: Sinal com ruído
subplot(3,1,2)
plot(t, xn, 'r')
title('Sinal com Ruído')
xlabel('Tempo (s)')
ylabel('Amplitude')
grid on

% 📌 Terceiro subplot: Sinal filtrado
subplot(3,1,3)
plot(t, y, 'k')
title('Sinal Filtrado (SG)')
xlabel('Tempo (s)')
ylabel('Amplitude')
grid on
