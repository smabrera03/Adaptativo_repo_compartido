%{

En este código se implementan los controladores IFT e IMC desarrollados

%}

delete(instrfindall);
clear; clc; close all;
S = load('resultados_IMC_IFT.mat');


%% Configuracion del ensayo
Texp = 10;           % Duracion [s]
Ts = S.Ts;          %Tiempo de muestreo
% Filtro de velocidad
alpha = 0.7;

%Definición del controlador obtenido por IMC:
kimc = S.kimc;
p = S.A(3);

%Definción del controlador obtenido por IFT:
Kp = S.par(1);
Ki = S.par(2);
%% Generar escalón de referencia 

N = ceil(Texp/Ts) + 1;

t = (0:N-1)'*Ts;

t_ini = 1; % Instante en el que ocurre el escalon [s]

Amp = 0.1;

escalon = zeros(N,1);
escalon(t >= t_ini) = Amp; %para t < t_ini, da cero, para t > t_ini da Amp

%% Abrir puerto serie
s = serial('COM11', ...
    'BaudRate', 115200, ...
    'Terminator', 'LF', ...
    'Timeout', 2);

fopen(s);
pause(5);
flushinput(s);

fprintf(s, '0\n');


% El puerto puede reiniciar el ESP8266 al abrirse
pause(2);
flushinput(s);
fprintf(s, '0\n');

fprintf("Esperando telemetria del Wemos...\n");

%% Esperar una trama valida
while true
    linea = fgetl(s); %extrae la línea de caracteres
    v = sscanf(linea, '%f'); %convierte los caracteres a un vector de flotantes

    if numel(v) == 4 && all(isfinite(v))
        break;
    end
end

fprintf("Adquisicion iniciada.\n");

%% Adquisicion en lazo cerrado

% Columnas:
% timestamp_us, q1, q2, u_wemos, referencia, tau_cmd
T = zeros(0,7);

t0 = tic;
t_ref_next = 0;
k = 1;

% Estado inicial del estimador de velocidad
q1_prev = v(2);
q2_prev = v(3);
ts_prev = v(1);
q1_p_f = 0;
q2_p_f = 0;

% Referencia inicial
r = escalon(k);
k = k + 1;
error = 0;
error_anterior = 0;
v = 0;
v_anterior = 0;
while toc(t0) < Texp

    % Leer telemetria: timestamp_us, q1, q2, u
    linea = fgetl(s); %extrae una línea de caracteres
    vn = sscanf(linea, '%f'); %extrae de la línea un vector de 4 flotantes

    if numel(vn) ~= 4 || any(~isfinite(vn))
        continue;
    end

    timestamp_us = vn(1); %Tiempo según el wemos [us]
    q1 = vn(2); %ángulo de la barra [rad]
    q2 = vn(3); %posición del carro [m]
    u_wemos = vn(4); %acción de control aplicada por el wemos

    % Intervalo real entre muestras segun micros() del Wemos
    dt = mod(timestamp_us - ts_prev, 2^32)*1e-6;

    if dt <= 0 || dt > 0.5
        ts_prev = timestamp_us;
        q2_prev = q2;
        q1_prev = q1;
        continue;
    end

    % Estimacion filtrada de la velocidad del carro
    q2_p_raw = (q2 - q2_prev)/dt;
    q2_p_f = alpha*q2_p_f + (1-alpha)*q2_p_raw;

    % Actualizar referencia PRBS
    t = toc(t0);

    t_actual = toc(t0);

    if t_actual < t_ini
        r = 0;
    else
        r = Amp;
    end

    % Control de posicion del carro
    % Realimentacion de estados
    error = r - q2;
    
    % CONTROLADOR IMC
    % q1_ref = (-1)*kimc*(error - p * error_anterior); 
    
    %CONTROLADOR POR IFT
    v = v_anterior + Kp*((1 + Ts*Ki)*error - error_anterior);
    q1_ref = -v;
    % Enviar q1_ref al Wemos
    fprintf(s, '%.6f\n', q1_ref);

    % Guardar telemetria y variables del controlador
    T(end+1,:) = [timestamp_us, q1, q2, q2_p_f ...
                  u_wemos, r, q1_ref];

    % Actualizar muestras anteriores
    q2_prev = q2;
    ts_prev = timestamp_us;
    error_anterior = error;
    v_anterior = v;
end

% Llevar el torque a cero al terminar
fprintf(s, '0\n');

fclose(s);
delete(s);
clear s;

%% Procesamiento de los datos
%{
Columnas de T:
  T(:,1) = timestamp_us -> Timestamp del Wemos [us] (micros(), 32 bits)
  T(:,2) = q1           -> Angulo de la barra medido [rad]
  T(:,3) = q2           -> Posicion del carro medida [m]
   T(:, 4) = q2_p_f   -> Velocidad del carro luego de pasar por el filtro
  T(:,5) = u_wemos      -> Accion de control aplicada, reportada por el Wemos [rad]
  T(:,6) = r            -> Referencia PRBS en ese instante [rad]
  T(:,7) = q1_ref       -> Consigna enviada por MATLAB al Wemos [rad]
%}
timestamp_us = T(:,1);
q1 = T(:,2); %ángulo de la barra [rad]
q2 = T(:,3); %posición del carro [m]
q2_p = T(:, 4);
u = T(:,5); %acción de control [rad]
r = T(:, 6);

% Tiempo relativo usando el reloj del Wemos.
% Contempla el desbordamiento de micros() a los ~71.6 min.
dt_us = mod(diff(timestamp_us), 2^32);
t = [0; cumsum(dt_us)] * 1e-6;

datos = table(t, timestamp_us, q1, q2, q2_p, u, r);

%% Graficos

figure;
subplot(2, 1, 1);
plot(t, q2, 'LineWidth', 1.5);
grid on;
title('Posición [m]');

subplot(2, 1, 2);
plot(t, r, 'LineWidth', 1.5);
grid on;
title('Referencia[m]');
ylim( [-1.1*Amp, 1.1*Amp]);


figure;

subplot(2,1,1);
plot(t, rad2deg(u));
grid on;
ylabel('u [°]');
title('Acción de control');

subplot(2, 1, 2);
plot(t, q2_p);
grid on;
ylabel('q2\_p');
title('Velocidad');

%% Guardar
%writetable(datos, 'datos_pendulo_prbs.csv');
%save('datos_pendulo_prbs.mat', 'datos', 'prbs', 'Ts_adq', 'Ts_prbs', 'A');

save('IFT_rta_escalon.mat', 'datos');

fprintf('\nMuestras adquiridas: %d\n', height(datos));
fprintf('Duracion registrada: %.3f s\n', t(end));
fprintf('Intervalo medio: %.3f ms\n', 1000*mean(diff(t)));
fprintf('Datos guardados.\n');