% Vaciar espacio de trabajo y cerrar figuras
close all;
clear;

%% Setup de simulación
nbrOfSetups = 100;   % Número de escenarios
nbrOfRealizations = 1000;    % Número de realizaciones

L = 20;         % Número de APs
N_AP = 4;        % Antenas por AP
N_H_RIS = 8;    % Número de filas de la RIS
N_V_RIS = 8;    % Número de columnas de la RIS
N_RIS = N_V_RIS*N_H_RIS;     % Número de elementos de la RIS
K = 10;          % Número de UEs
tau_c = 20000;     % Longitud del bloque de coherencia
N_ortogonal_pilots = K;     % Cantidad de pilotos ortogonales para canales agregados AP-
N_ortogonal_pilots_ris = 1;     % Cantidad de pilotos ortogonales para canales de las RIS
p = 100;         % Potencia de transmisión (mW)
fc = 3.5;         % Frecuencia (GHz)
LoS = 2;         % Linea de visión directa
% Desviación estándar angular en el modelo de dispersión local (en radianes)
ASD_varphi = deg2rad(15);  % angulo de azimut 
ASD_theta = deg2rad(15);  % angulo de elevación
groupRIS_size = 64;         % 1,4,16,64

% Arreglos 3D para guardar resultados por tipo de canal 
SE_PMMSE_DCC = zeros(K, nbrOfSetups, 6);  

%% Numero de RIS
%S_values = [0,5,10,20,50,75];
S_values = 5;
for s = 1:length(S_values)
    S = S_values(s);
    tau_p = K + S*(N_RIS/groupRIS_size+1);
    % tau_p = K;
    %for n = 1:nbrOfSetups
        n = 10;
        disp(['Setup ' num2str(n) '/' num2str(nbrOfSetups) ' asistido por ' num2str(S) ' RIS']);
    
        % Generar escenario
        [R_AP_UE,R_AP_RIS1,R_AP_RIS2,R_RIS_UE,pilotIndex,D,HMean_AP_UE, HMean_AP_RIS, HMean_RIS_UE, probLoS_AP_UE, probLoS_RIS_UE, gainOverNoisedB_RIS_UE] = setup(L,K,N_AP,N_RIS,N_ortogonal_pilots,n,ASD_varphi,ASD_theta,LoS,fc,S,N_H_RIS,N_V_RIS);
        
        % Asignacion de RIS
        if S == 0
            risAssignment = [];
        else
            risAssignment = assignRIS(probLoS_AP_UE, probLoS_RIS_UE,gainOverNoisedB_RIS_UE);
        end
        
        % Generar canales
        [H_AP_UE,HMean_AP_UE,HMean_RIS_UE,HMean_AP_RIS,H_AP_RIS,H_RIS_UE,Ngroup] = channelGeneration(R_AP_UE,R_AP_RIS1,R_AP_RIS2,R_RIS_UE,nbrOfRealizations,L,K,S,N_AP,N_RIS,HMean_AP_UE,HMean_AP_RIS,HMean_RIS_UE,groupRIS_size,N_H_RIS,N_V_RIS);
        clear R_AP_RIS1 R_AP_RIS2 R_RIS_UE;
        % Canal en cascada
        
        H_cascade = zeros(L*N_AP,S*N_RIS,nbrOfRealizations,K);
        HMean_cascade = zeros(L*N_AP,S*N_RIS,nbrOfRealizations,K);
        for m = 1:S
            for k = 1:K
                h_ris_ue = H_RIS_UE((m-1)*N_RIS+1 : m*N_RIS, :, k); 
                hMean_ris_ue = HMean_RIS_UE((m-1)*N_RIS+1 : m*N_RIS, :, k); 
                for t = 1:nbrOfRealizations
                    for l = 1:L
                        h_ap_ris = H_AP_RIS((l-1)*N_AP+1 : l*N_AP, (m-1)*N_RIS+1 : m*N_RIS, t);
                        H_cascade((l-1)*N_AP+1 : l*N_AP,(m-1)*N_RIS+1 : m*N_RIS,t,k) = h_ap_ris .* (h_ris_ue(:, t).');
                        hMean_ap_ris = HMean_AP_RIS((l-1)*N_AP+1 : l*N_AP, (m-1)*N_RIS+1 : m*N_RIS, t);
                        HMean_cascade((l-1)*N_AP+1 : l*N_AP,(m-1)*N_RIS+1 : m*N_RIS,t,k) = hMean_ap_ris .* (hMean_ris_ue(:, t).');
                    end
                end
            end
        end

        % Estimar los canales en cascada
        if(groupRIS_size > 1)
            [H_cascade_grouped,HMean_cascade_grouped] = RISGrouping(H_cascade,HMean_cascade, Ngroup, groupRIS_size, L,N_AP,S,nbrOfRealizations,K,N_RIS,N_V_RIS,N_H_RIS);
            clear H_cascade HMean_cascade;
            [R_cascade] = R_cascadeCalc(H_cascade_grouped, HMean_cascade_grouped, N_AP, Ngroup, L, S, nbrOfRealizations, K);
            [Hhat,~,~,Hhat_cascade] = channelEstimates(H_AP_UE,HMean_AP_UE,HMean_AP_RIS,HMean_RIS_UE,H_cascade_grouped,R_AP_UE,R_cascade,nbrOfRealizations,L,K,N_AP,N_ortogonal_pilots,N_ortogonal_pilots_ris,pilotIndex,p,risAssignment,S,Ngroup,HMean_cascade_grouped,N_H_RIS,N_V_RIS);
        else
            [R_cascade] = R_cascadeCalc(H_cascade, HMean_cascade, N_AP, Ngroup, L, S, nbrOfRealizations, K);
            clear HMean_cascade;
            [Hhat,~,~,Hhat_cascade] = channelEstimates(H_AP_UE,HMean_AP_UE,HMean_AP_RIS,HMean_RIS_UE,H_cascade,R_AP_UE,R_cascade,nbrOfRealizations,L,K,N_AP,N_ortogonal_pilots,N_ortogonal_pilots_ris,pilotIndex,p,risAssignment,S,Ngroup,[],N_H_RIS,N_V_RIS);
        end

        % Calcular las fases de los elementos de las RIS
        [thetaMatrix] = PhaseCalc(Hhat, Hhat_cascade, risAssignment, N_AP, N_RIS, Ngroup, groupRIS_size, L, S, nbrOfRealizations, p, N_V_RIS, N_H_RIS);
        
        % Calcular la matriz de correlación equivalente
        [R_eq, H_eq, HMean_eq] = R_eqCalc(thetaMatrix, H_AP_RIS, H_RIS_UE, HMean_AP_RIS, HMean_RIS_UE, H_AP_UE, HMean_AP_UE, N_AP, L, K, nbrOfRealizations);
        
        % Estimar el canal agregado
        [Hhat_agregated,B_agregated,C_agregated] = channelEstimates(H_eq,HMean_eq,[],[],[],R_eq,[],nbrOfRealizations,L,K,N_AP,N_ortogonal_pilots,[],pilotIndex,p,risAssignment,S,[]);
        
        % % Calcular SE
        [SE_P_MMSE, SE_MR_dist] = SE_uplink(Hhat_agregated,H_eq,D,B_agregated,C_agregated,tau_c,tau_p,nbrOfRealizations,N_AP,K,L,p,R_eq,pilotIndex);

       
        % Guardar resultados en la dimensión
        SE_PMMSE_DCC(:,n,s) = SE_P_MMSE;

        clear Hhat H_cascade Hhat_cascade Hhat_agregated H_eq B_agregated C_agregated R_eq HMean_cascade;
    %end
end

save('D:\URJC\TFG\Imperfect-RISPhase-CSI\Cambios-V1\SE_GroupOf64_100Setups_5RIS_10UE_noPrelog')

%% Graficar resultados
% figure; hold on; box on;
% set(gca,'fontsize',16);
% 
% % P-MMSE 
% aux1 = SE_PMMSE_DCC(:,:,1); % 0 RIS
% aux2 = SE_PMMSE_DCC(:,:,2); % 5 RIS
% aux3 = SE_PMMSE_DCC(:,:,3); % 10 RIS
% aux4 = SE_PMMSE_DCC(:,:,4); % 20 RIS
% aux5 = SE_PMMSE_DCC(:,:,5); % 50 RIS
% aux6 = SE_PMMSE_DCC(:,:,6); % 75 RIS
% 
% 
% plot(sort(aux1(:)), linspace(0,1,K*nbrOfSetups), 'k-', 'LineWidth', 2);
% plot(sort(aux2(:)), linspace(0,1,K*nbrOfSetups), 'r-',  'LineWidth', 2);
% plot(sort(aux3(:)), linspace(0,1,K*nbrOfSetups), 'g-', 'LineWidth', 2);
% plot(sort(aux4(:)), linspace(0,1,K*nbrOfSetups), 'b-', 'LineWidth', 2);
% plot(sort(aux5(:)), linspace(0,1,K*nbrOfSetups), 'm-',  'LineWidth', 2);
% plot(sort(aux6(:)), linspace(0,1,K*nbrOfSetups), 'y-', 'LineWidth', 2);
% 
% % % Ejes y leyenda
% xlabel('Spectral efficiency [bit/s/Hz]', 'Interpreter', 'Latex');
% ylabel('CDF', 'Interpreter', 'Latex');
% %legend({'P-MMSE 1 RIS 1 UE'}, 'Interpreter', 'Latex', 'Location', 'SouthEast');
% legend({'P-MMSE 0 RIS', 'P-MMSE 5 RIS', 'P-MMSE 10 RIS', 'P-MMSE 20 RIS', 'P-MMSE 50 RIS','P-MMSE 75 RIS'}, 'Interpreter', 'Latex', 'Location', 'SouthEast');
% xlim([0 30]);