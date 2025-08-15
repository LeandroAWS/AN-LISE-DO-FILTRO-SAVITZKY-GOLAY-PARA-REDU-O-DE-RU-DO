% filtro suavizador SG - smooth
clear all
close all
b=[5 -30 75 131 75 -30 5]'/231;   % filtro SG m=5, janela=7
figure
freqz(b,1)

Nppc=256;
Fs=Nppc*60;
N=12*Nppc;          % num total de dados

t=(0:N-1)/Fs;
x=(cos(2*pi*60*t)+0.08*cos(2*pi*60*15*t+pi/4)+ 0.05*cos(2*pi*60*50*t+pi/3))';
SNR=10;
xn=awgn(x,SNR);

%plot(xn)

xbuf=xn(1:7);
y = zeros(size(xn)); % Inicializa y
for n=4:N-4
    y(n)=b'*xbuf;
    xbuf=[xbuf(2:7);xn(4+n)];
    
end
bd=[ 1];
xd=filter(bd,1,x);

% td=t(5:end);
% plot(td,xd(1:end-4),td,y)

figure
plot(xd)
hold on
%plot(xn)
plot(y,'k')
legend('desejado','filtrado')
