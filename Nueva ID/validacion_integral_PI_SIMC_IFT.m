%% HITO 3 - Validacion integral de la familia PI (solo simulacion)
% No requiere Wemos ni toolboxes adicionales. MATLAB R2019b o posterior.
% El antecedente IFT se lee del ZIP original, nunca se repite en hardware.
clear; close all; clc;
base=fileparts(mfilename('fullpath')); if isempty(base), base=pwd; end
out=fullfile(base,'graficos_validacion_integral'); if ~isfolder(out), mkdir(out); end
S=load(fullfile(base,'resultados_IMC_IFT.mat'),'par','par0','Ts','beta','Jhist','hist');
Ts=.05; assert(abs(S.Ts-Ts)<1e-8); p=.790869; b=.01983333;
kv=b/(Ts*(1-p)); theta=Ts/2+Ts*p/(1-p); beta=S.beta;
P=[S.par0(:), simc(kv,theta,beta), S.par(:)]; names=["PI inicial";"PI-SIMC";"PI-IFT"];
t=(0:Ts:60)'; r=.1*double(t>=2); N=numel(t); zero=zeros(N,1);
% v=-q1; perturbacion angular d se suma a q1 (angulo fisico ideal).
% La planta recibe v-d. Ruido n se suma exclusivamente a y medida.
% NO hay saturacion; los picos son indicadores, no limites de HW.
%% 1. Estabilidad nominal y escalon largo
M=zeros(3,7); Y=zeros(N,3); Q=Y;
f=figure('Color','w'); a=linspace(0,2*pi,400); plot(cos(a),sin(a),'k--','DisplayName','Circulo unitario'); hold on; grid on; axis equal;
for j=1:3
    rho=max(abs(polesPI(p,b,Ts,P(:,j)))); assert(rho<1,'PI nominal inestable');
    z=polesPI(p,b,Ts,P(:,j)); plot(real(z),imag(z),'x','MarkerSize',9,'LineWidth',2,'DisplayName',char(names(j)));
    [Y(:,j),Q(:,j)]=runPI(r,p,b,Ts,P(:,j),zero,zero,0);
    M(j,:)=[rho, metrics(t,r,Y(:,j),Q(:,j),2)];
end
xlabel('Re(z)'); ylabel('Im(z)'); legend('Location','best'); title('Polos nominales de lazo cerrado'); export(f,out,'01_polos');
Tnom=array2table(M,'VariableNames',{'Rho','RMSE_mm','Mp_pct','Ts2_s','Ess_mm','Pico_rad','RMS_rad'}); Tnom=addvars(Tnom,names,'Before',1,'NewVariableNames','Controlador');
disp('ESCALON LARGO Y ESTABILIDAD'); disp(Tnom); writetable(Tnom,fullfile(out,'escalon_largo.csv'));
plotPair(t,r,Y,Q,names,out,'02_escalon_largo','Escalon de 0.1 m');
%% 2. Barrido SIMC: comparar sin reajustar el IFT
betas=[.25 .5 .75 1 1.5 2 3 4]'; MB=nan(numel(betas),9);
for j=1:numel(betas)
    par=simc(kv,theta,betas(j)); rho=max(abs(polesPI(p,b,Ts,par)));
    MB(j,1:3)=[par' rho];
    if rho<1, [y,q]=runPI(r,p,b,Ts,par,zero,zero,0); MB(j,4:9)=metrics(t,r,y,q,2); end
end
Tb=array2table([betas MB],'VariableNames',{'Beta_s','Kp','Ki_1_s','Rho','RMSE_mm','Mp_pct','Ts2_s','Ess_mm','Pico_rad','RMS_rad'}); disp('BARRIDO SIMC'); disp(Tb); writetable(Tb,fullfile(out,'barrido_SIMC.csv'));
f=figure('Color','w'); subplot(2,2,1); plot(betas,MB(:,3),'o-'); yline(1,'k--'); ylabel('Radio espectral'); grid on;
subplot(2,2,2); plot(betas,MB(:,5),'o-'); ylabel('Sobreimpulso [%]'); grid on;
subplot(2,2,3); plot(betas,MB(:,6),'o-'); ylabel('Establecimiento [s]'); xlabel('Beta [s]'); grid on;
subplot(2,2,4); plot(betas,MB(:,8),'o-'); ylabel('Pico angular [rad]'); xlabel('Beta [s]'); grid on; export(f,out,'03_barrido_SIMC');
%% 3. Perturbaciones: pulso de 1 grado y sesgo permanente de 1 grado
% Se aplican a los 20 s, para separar seguimiento y rechazo.
D=[deg2rad(1)*double(t>=20 & t<21), deg2rad(1)*double(t>=20)];
sc=["Pulso";"Constante"]; rows=cell(6,6); ii=0;
for h=1:2
    Yd=zeros(N,3); Qd=Yd;
    for j=1:3
        [Yd(:,j),Qd(:,j)]=runPI(r,p,b,Ts,P(:,j),D(:,h),zero,0);
        % Diferencia respecto de la MISMA trayectoria sin perturbacion.
        delta=Yd(:,j)-Y(:,j); id=t>=20; tail=t>=55;
        ii=ii+1; rows(ii,:)={sc(h),names(j),1000*max(abs(delta(id))),1000*mean(delta(tail)),1000*sqrt(mean(delta(id).^2)),max(abs(Qd(:,j)))};
    end
    f=figure('Color','w'); subplot(3,1,1); plot(t,D(:,h)*180/pi); ylabel('d [grados]'); grid on; title(sc(h));
    subplot(3,1,2); plot(t,1000*(Yd-Y),'LineWidth',1.3); ylabel('Desvio [mm]'); legend(names); grid on;
    subplot(3,1,3); plot(t,Qd,'LineWidth',1.2); ylabel('q1 ideal [rad]'); xlabel('Tiempo [s]'); grid on; export(f,out,sprintf('04_perturbacion_%d',h));
end
Td=cell2table(rows,'VariableNames',{'Ensayo','Controlador','DesvioMax_mm','DesvioFinal_mm','RMSE_desvio_mm','Pico_rad'}); disp('RECHAZO DE PERTURBACIONES'); disp(Td); writetable(Td,fullfile(out,'perturbaciones.csv'));
%% 4. Incertidumbre: variar amortiguamiento discreto p y ganancia b
% p'=p*(1+delta); todos los polos incrementales quedan en (0,1).
% Grilla cartesiana: 25 plantas x 3 controladores; prueba finita, no garantia robusta.
factors=[.8 .9 1 1.1 1.2]; rows=cell(75,7); ii=0; Rho=zeros(5,5,3);
for ip=1:5
 for ib=1:5
  pp=p*factors(ip); bb=b*factors(ib);
  for j=1:3
    rho=max(abs(polesPI(pp,bb,Ts,P(:,j)))); Rho(ip,ib,j)=rho; mm=nan(1,6);
    if rho<1, [y,q]=runPI(r,pp,bb,Ts,P(:,j),zero,zero,0); mm=metrics(t,r,y,q,2); end
    ii=ii+1; rows(ii,:)={names(j),pp,bb,rho,rho<1,mm(1),mm(5)};
  end
 end
end
Tr=cell2table(rows,'VariableNames',{'Controlador','p','b','Rho','Estable','RMSE_mm','Pico_rad'}); writetable(Tr,fullfile(out,'robustez.csv'));
f=figure('Color','w'); for j=1:3, subplot(1,3,j); imagesc(factors,factors,Rho(:,:,j)); axis xy; colorbar; caxis([min(Rho(:)) max(1,max(Rho(:)))]); xlabel('Factor b'); ylabel('Factor p'); title(names(j)); end; export(f,out,'05_robustez');
for j=1:3, rr=Rho(:,:,j); fprintf('%s: %d/25 plantas estables, rho max=%.6f\n',names(j),sum(rr(:)<1),max(rr(:))); end
%% 5. Ruido de medicion: misma realizacion para los tres PI
% Niveles hipoteticos de prueba, NO estimaciones del sensor real.
rng(1234); n0=randn(N,1); sigmas=[.0005 .001 .002]; rows=cell(9,6); ii=0;
for h=1:3
    Yn=zeros(N,3); Qn=Yn;
    for j=1:3
        [Yn(:,j),Qn(:,j)]=runPI(r,p,b,Ts,P(:,j),zero,sigmas(h)*n0,0);
        id=t>=40; ii=ii+1; rows(ii,:)={1000*sigmas(h),names(j),1000*sqrt(mean((r-Yn(:,j)).^2)),1000*sqrt(mean((r(id)-Yn(id,j)).^2)),sqrt(mean(Qn(id,j).^2)),max(abs(Qn(:,j)))};
    end
    if h==3, plotPair(t,r,Yn,Qn,names,out,'06_ruido','Ruido de medicion: sigma = 2 mm (salida verdadera)'); end
end
Tn=cell2table(rows,'VariableNames',{'Sigma_mm','Controlador','RMSE_mm','RMSE_regimen_mm','RMS_angulo_regimen_rad','Pico_rad'}); disp('RUIDO DE MEDICION'); disp(Tn); writetable(Tn,fullfile(out,'ruido.csv'));
%% 6. Modelo fisico no lineal del Hito 3 original
% Fuente: H3_Sintonizacion_PID_IMC.ipynb; m=.033, friccion=.15, g=9.8.
% Se compara SOLO el subsistema mecanico, con angulo ideal. El modelo
% original completo incluye un accionamiento cuya interfaz no coincide
% necesariamente con q1_ref del Wemos. No se lo afirma validado aqui.
% dx/dt=w, dw/dt=-g*sin(q1)-(friccion/m)*w. Signo experimental.
% Se integra exactamente durante cada ZOH (q1 constante en cada intervalo).
Ylin=zeros(N,3); Ynl=Ylin; Qnl=Ylin; rows=cell(3,6);
for j=1:3
    [Ylin(:,j),~]=runPI(r,p,b,Ts,P(:,j),zero,zero,1);
    [Ynl(:,j),Qnl(:,j)]=runPI(r,p,b,Ts,P(:,j),zero,zero,2);
    rows(j,:)={names(j),1000*sqrt(mean((Ynl(:,j)-Y(:,j)).^2)),1000*max(abs(Ynl(:,j)-Ylin(:,j))),1000*sqrt(mean((r-Ynl(:,j)).^2)),max(abs(Qnl(:,j))),100*max(abs(1-sincLocal(Qnl(:,j))))};
end
Tnl=cell2table(rows,'VariableNames',{'Controlador','RMSE_NL_vs_ARMAX_mm','Max_NL_vs_Lineal_mm','RMSE_ref_NL_mm','Pico_rad','Error_seno_max_pct'}); disp('MODELO MECANICO NO LINEAL'); disp(Tnl); writetable(Tnl,fullfile(out,'no_lineal.csv'));
f=figure('Color','w'); for j=1:3, subplot(3,1,j); plot(t,r,'k:',t,Y(:,j),t,Ylin(:,j),'--',t,Ynl(:,j),'-.','LineWidth',1.15); grid on; ylabel('y [m]'); title(names(j)); legend('Referencia','ARMAX','Fisico lineal','Fisico no lineal','Location','best'); end; xlabel('Tiempo [s]'); export(f,out,'07_no_lineal');
%% 7. Antecedente experimental original (sin nueva adquisicion)
zip=fullfile(base,'H3__Cabrera__Gabay.zip'); H=[];
fh=fullfile(base,'IFT_historico.mat');
if ~isfile(fh) && isfile(zip)
    temp=tempname; mkdir(temp); cleaner=onCleanup(@()rmdir(temp,'s')); unzip(zip,temp);
    fh=fullfile(temp,'H3','resultados_simulaciones','Ajuste PID.mat');
end
if isfile(fh)
    H=load(fh,'th','Jhist','Ts','lambda','t','ref','ym','y0','y_final','u0','u_final');
    Jini=.5*mean((H.y0(:)-H.ym(:)).^2+H.lambda*H.u0(:).^2);
    Jfin=.5*mean((H.y_final(:)-H.ym(:)).^2+H.lambda*H.u_final(:).^2);
    fprintf('IFT historico: ensayos inicial/final J=%.9g -> %.9g, reduccion %.4f %%\n',Jini,Jfin,100*(1-Jfin/Jini));
    fprintf('IFT historico: Ts eje=%.4f, lambda=%.4f, reduccion entre Jhist(1) y Jhist(end)=%.4f %%\n',H.Ts,H.lambda,100*(1-H.Jhist(end)/H.Jhist(1)));
    disp('Ganancias historicas inicial y final (parametrizacion discreta original):'); disp(H.th(:,[1 end]));
    f=figure('Color','w'); subplot(3,1,1); plot(1:numel(H.Jhist),H.Jhist,'o-'); grid on; ylabel('J historico'); title('IFT historico - no comparable directamente con el nuevo costo');
    subplot(3,1,2); plot(0:size(H.th,2)-1,H.th(2,:),'o-'); grid on; ylabel('ki discreto'); xlabel('Iteracion');
    subplot(3,1,3); plot(H.t,H.ref,'k:',H.t,H.ym,'k--',H.t,H.y0,H.t,H.y_final); grid on; ylabel('y [m]'); xlabel('Tiempo [s]'); legend('r','Deseada','Inicial','Final','Location','best'); export(f,out,'08_IFT_historico');
    % Jhist no incluye necesariamente la evaluacion posterior a la ultima actualizacion.
    % Se evita trasladar ki discreto a 1/s: el bucle fisico original tenia dt variable.
    clear cleaner
else, warning('IFT_historico.mat y ZIP original ausentes: se omite antecedente historico.'); end
fprintf('IFT nuevo: reduccion de costo %.4f %%\n',100*(1-S.Jhist(end)/S.Jhist(1)));
save(fullfile(out,'resultados_integrales.mat'),'Tnom','Tb','Td','Tr','Tn','Tnl','P','Rho','H');
%% FUNCIONES LOCALES
function par=simc(kv,theta,beta)
par=[1/(kv*(beta+theta));1/(4*(beta+theta))];
end
function z=polesPI(p,b,Ts,par)
A=[1 -(1+p) p]; K=par(1); I=par(2);
if I==0, z=roots(A+[0 b*K 0]); else, z=roots(conv(A,[1 -1])+[0 b*K*(1+I*Ts) -b*K 0]); end
end
function [y,q]=runPI(r,p,b,Ts,par,d,n,mode)
N=numel(r); y=zeros(N,1); q=y; dy=0; w=0; I=0; a=.15/.033; g=9.8; E=exp(-a*Ts);
for k=1:N
 if k>1
  if mode==0, dy=p*dy-b*(q(k-1)+d(k-1)); y(k)=y(k-1)+dy;
  else
   ang=q(k-1)+d(k-1); if mode==2, ang=sin(ang); end
   winf=-g*ang/a; y(k)=y(k-1)+winf*Ts+(w-winf)*(1-E)/a; w=winf+(w-winf)*E;
  end
 end
 e=r(k)-y(k)-n(k); if par(2)~=0, I=I+Ts*e; end
 q(k)=-par(1)*(e+par(2)*I);
end
end
function M=metrics(t,r,y,q,tstep)
id=find(t>=tstep); dr=r(id(1))-r(id(1)-1); yy=y(id); rr=r(id); tt=t(id); mp=100*max(0,max(sign(dr)*(yy-rr)))/abs(dr);
last=find(abs(yy-rr)>.02*abs(dr),1,'last'); if isempty(last), k=1; else, k=last+1; end
st=NaN; if k<=numel(tt) && tt(end)-tt(k)>=1, st=tt(k)-tt(1); end
M=[1000*sqrt(mean((r-y).^2)),mp,st,1000*mean(r(t>=55)-y(t>=55)),max(abs(q)),sqrt(mean(q.^2))];
end
function plotPair(t,r,Y,Q,names,out,file,ttl)
f=figure('Color','w'); subplot(2,1,1); plot(t,r,'k:',t,Y,'LineWidth',1.2); grid on; ylabel('Posicion [m]'); title(ttl); legend(["Referencia";names],'Location','best');
subplot(2,1,2); plot(t,Q,'LineWidth',1.2); grid on; ylabel('q1 ideal [rad]'); xlabel('Tiempo [s]'); legend(names,'Location','best'); export(f,out,file);
end
function export(f,out,name)
print(f,fullfile(out,[name '.png']),'-dpng','-r160');
end
function v=sincLocal(x)
v=ones(size(x)); id=abs(x)>1e-12; v(id)=sin(x(id))./x(id);
end
