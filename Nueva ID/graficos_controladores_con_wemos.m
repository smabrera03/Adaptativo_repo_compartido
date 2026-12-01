clc; clear; close all;
S = load('IMC_rta_escalon.mat');

%los variables se guardaron como tablas, no como arrays. Tengo que forzar
%la conversión
t = table2array(S.datos(:,1));
q2 = table2array(S.datos(:,4));
q2_p = table2array(S.datos(:,5));
u = table2array(S.datos(:,6));
r = table2array(S.datos(:,7));
Amp = max(r,[],'all');
%% Gráficos

figure;

subplot(2,1,1);

plot(t, r, 'b', 'LineWidth', 1.5);
hold on;
plot(t, q2, 'r', 'LineWidth', 1.5);

grid on;

ylabel('Posición [m]');
title('Respuesta del sistema');
legend('Referencia', 'Posición', 'Location', 'best');

subplot(2,1,2);

plot(t, rad2deg(u), 'LineWidth', 1.5);

grid on;

xlabel('Tiempo [s]');
ylabel('u [°]');
title('Acción de control');

fig1 = gcf;
exportgraphics(fig1, 'graficos_IMC_IFT\Respuesta al escalon IMC.png', 'ContentType', 'image', 'Resolution', 300);

%%
clear; close all; clc;
S = load('IFT_rta_escalon.mat');
t = table2array(S.datos(:,1));
q2 = table2array(S.datos(:,4));
q2_p = table2array(S.datos(:,5));
u = table2array(S.datos(:,6));
r = table2array(S.datos(:,7));
Amp = max(r,[],'all');

%%

figure;

subplot(2,1,1);

plot(t, r, 'b', 'LineWidth', 1.5);
hold on;
plot(t, q2, 'r', 'LineWidth', 1.5);

grid on;

xlim([min(t), max(t)]);
ylabel('Posición [m]');
title('Respuesta del sistema');
legend('Referencia', 'Posición', 'Location', 'best');

subplot(2,1,2);

plot(t, rad2deg(u), 'LineWidth', 1.5);

grid on;

xlabel('Tiempo [s]');
xlim([min(t), max(t)]);
ylabel('u [°]');
title('Acción de control');

fig1 = gcf;
exportgraphics(fig1, 'graficos_IMC_IFT\Respuesta al escalon IFT.png', 'ContentType', 'image', 'Resolution', 300);