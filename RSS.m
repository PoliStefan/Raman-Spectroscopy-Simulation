clear; clc; close all;
%% 1. Definirea axei si a Etalonului (Aspirina)
omega = 350:1:3500;
lorentz = @(w, w0, I0, gamma) (I0 * gamma^2) ./ ((w - w0).^2 + gamma^2);
varfuri_asp = [942, 0.15, 15; 1053, 0.55, 15; 1305, 0.30, 20; 1613, 0.90, 25; 2998,
0.15, 20; 3073, 0.18, 25];
spectru_asp_etalon = zeros(size(omega));
for i = 1:size(varfuri_asp, 1)
spectru_asp_etalon = spectru_asp_etalon + lorentz(omega, varfuri_asp(i,1),
varfuri_asp(i,2), varfuri_asp(i,3));
end
%% 2.
fprintf('\n===================================================\n');
fprintf('MENIU SIMULARE FT-RAMAN\n');
fprintf('===================================================\n');
fprintf('1. Simulare Amestec (30%% Aspirina + 70%% Amidon de Porumb)\n');
fprintf('2. Simulare Substanta Necunoscuta (Spectru Complet Aleatoriu)\n');
fprintf('3. Simulare Proba Conforma (Aspirina Autentica cu mici deviatii)\n');
fprintf('===================================================\n');
optiune = input('Selectati optiunea dorita tastand 1, 2 sau 3 si apasati ENTER: ');
%% 3.
if optiune == 1
titlu_proba = 'Amestec (30% Asp + 70% Amidon)';
SNR = 12;
varfuri_amd = [477, 0.90, 30; 970, 0.30, 25; 2911, 0.40, 35];
spectru_secundar = zeros(size(omega));
for i = 1:size(varfuri_amd, 1)
spectru_secundar = spectru_secundar + lorentz(omega, varfuri_amd(i,1),
varfuri_amd(i,2), varfuri_amd(i,3));
end
proba_ideala = 0.30 * spectru_asp_etalon + 0.70 * spectru_secundar;
elseif optiune == 2
titlu_proba = 'Substanta Aleatorie (Random)';
SNR = 12;
nr_varfuri_random = randi([3, 7]);
spectru_secundar = zeros(size(omega));
for i = 1:nr_varfuri_random
poz_rand = randi([450, 3300]);
int_rand = rand() * 0.8 + 0.2;
lat_rand = randi([15, 50]);
spectru_secundar = spectru_secundar + lorentz(omega, poz_rand, int_rand,
lat_rand);
end
proba_ideala = spectru_secundar;
if max(proba_ideala) > 0
proba_ideala = proba_ideala / max(proba_ideala);
end
elseif optiune == 3
titlu_proba = 'Aspirina Autentica (Proba Conforma)';
SNR = 25;
spectru_secundar = zeros(size(omega));
proba_ideala = zeros(size(omega));
for i = 1:size(varfuri_asp, 1)
dev_poz = (rand() - 0.5) * 4;
dev_int = 1 + (rand() - 0.5) * 0.06;
dev_lat = 1 + (rand() - 0.5) * 0.10;
w0_deviat = varfuri_asp(i,1) + dev_poz;
I0_deviat = varfuri_asp(i,2) * dev_int;
gamma_deviat = varfuri_asp(i,3) * dev_lat;
proba_ideala = proba_ideala + lorentz(omega, w0_deviat, I0_deviat,
gamma_deviat);
end
else
error('Eroare: Optiune invalida! Va rugam sa rulati scriptul din nou si sa
alegeti 1, 2 sau 3.');
end
%% 4.
putere_semnal = mean(proba_ideala.^2);
putere_zgomot = putere_semnal / (10^(SNR/10));
proba_zgomotoasa = proba_ideala + sqrt(putere_zgomot) * randn(size(proba_ideala));
proba_zgomotoasa(proba_zgomotoasa < 0) = 0;
R_matrix = corrcoef(spectru_asp_etalon, proba_zgomotoasa);
r_pearson = R_matrix(1,2);
%% 5.
prag_acceptare = 0.95;
fprintf('\n===================================================\n');
fprintf('REZULTAT ANALIZA STATISTICA FT-RAMAN\n');
fprintf('===================================================\n');
fprintf('Proba testata: %s\n', titlu_proba);
fprintf('Zgomot curent (SNR): %d dB\n', SNR);
fprintf('Coeficient de corelatie Pearson (r): %.4f\n', r_pearson);
fprintf('Pragul de acceptare: %.2f (95%%)\n', prag_acceptare);
fprintf('---------------------------------------------------\n');
if r_pearson >= prag_acceptare
fprintf('STATUS: PRODUS CONFORM\n');
fprintf('Rezultat: Aspirina Autentica. Amprenta spectrala coincide cu
etalonul.\n');
else
fprintf('STATUS: PRODUS NECONFORM\n');
fprintf('STATUS ALERTA: SUSPECT DE CONTRAFACERE\n');
fprintf('Motiv: Corelatie spectrala scazuta sub pragul minim.\n');
end
fprintf('===================================================\n');
%% 6.
figure('Name', 'Analiza Spectrala interactiva', 'NumberTitle', 'off');
subplot(2,1,1);
plot(omega, spectru_asp_etalon, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Aspirina
Pura (Etalon)');
hold on;
if optiune == 1 || optiune == 2
plot(omega, spectru_secundar, 'g--', 'LineWidth', 1.5, 'DisplayName', 'Substanta
Secundara/Contaminant');
end
grid on;
xlim([350 3500]); ylim([0 1.2]);
xlabel('Numar de unda \omega (cm^{-1})'); ylabel('Intensitate Raman (u.a.)');
title('Spectre de Referinta (Componente Individuale)');
legend('Location', 'northeast');
subplot(2,1,2);
plot(omega, proba_zgomotoasa, 'r-', 'LineWidth', 1.2, 'DisplayName', 'Semnal Captat
de Spectrometru');
grid on;
xlim([350 3500]); ylim([0 1.2]);
xlabel('Numar de unda \omega (cm^{-1})'); ylabel('Intensitate Raman (u.a.)');
title(sprintf('Spectrul Probei Analizate: %s (r = %.4f | SNR = %d dB)', titlu_proba,
r_pearson, SNR));
legend('Location', 'northeast');
