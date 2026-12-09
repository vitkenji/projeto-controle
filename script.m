clear; clc; close all;

K = 160;
a = 8;
b = 20;

Kv_des = 10;
MG_des = 30;
MF_des = 80;

s = tf('s');
numG = K;
denG = conv([1 0], conv([1 a], [1 b]));
G = tf(numG, denG);

polosG = pole(G);
zerosG = zero(G);
n = length(polosG);
m = length(zerosG);
Kv_orig = K / (a * b);

sigma_a = (sum(polosG) - sum(zerosG)) / (n - m);
ang_assint = ((2*(0:(n - m - 1)) + 1) * 180) / (n - m);

raizes_break = roots(polyder(denG));
s_break = raizes_break(raizes_break < 0 & raizes_break > -a);
K_break = -polyval(denG, s_break) / K;

Kc = (denG(2) * denG(3)) / K;
w_pc_orig = sqrt(denG(3));

[MG_orig, MF_orig, w_cf_orig, w_cg_orig] = margin(G);
MG_orig_dB = 20 * log10(MG_orig);
[mag_wcf, ~] = bode(G, w_cf_orig);
[~, phase_wcg] = bode(G, w_cg_orig);
mag_wcf_dB = 20 * log10(mag_wcf);

fprintf('--- ITEM (a) ---\n');
fprintf('Centroide = %.2f | Assintotas = %.0f, %.0f, %.0f deg\n', sigma_a, ang_assint);
fprintf('Breakaway: s = %.2f (K = %.2f)\n', s_break, K_break);
fprintf('Kc = %.2f (K_total = %.2f) | w_pc = %.2f rad/s\n', Kc, K*Kc, w_pc_orig);
fprintf('MG_orig = %.2f dB | MF_orig = %.2f deg (w_gc = %.2f rad/s)\n\n', MG_orig_dB, MF_orig, w_cg_orig);

f1 = figure('Color', 'w', 'Position', [100 100 840 660]);
theme(f1, 'light');
k_lgr = unique([0, logspace(-4, 3.5, 4000), K_break, Kc]);
r_lgr = rlocus(G, k_lgr);

hold on;
xline(0, '-', 'Color', [0.55 0.55 0.55], 'HandleVisibility', 'off');
yline(0, '-', 'Color', [0.55 0.55 0.55], 'HandleVisibility', 'off');
plot(real(r_lgr(1,:)), imag(r_lgr(1,:)), '-', 'Color', [0 0.28 0.72], 'LineWidth', 2, 'DisplayName', 'Ramos LGR');
for i = 2:size(r_lgr, 1)
    plot(real(r_lgr(i,:)), imag(r_lgr(i,:)), '-', 'Color', [0 0.28 0.72], 'LineWidth', 2, 'HandleVisibility', 'off');
end
plot(real(polosG), imag(polosG), 'rx', 'MarkerSize', 9, 'LineWidth', 2, 'DisplayName', 'Polos MA');
plot(sigma_a, 0, 'kd', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'DisplayName', 'Centroide');
plot(s_break, 0, 'o', 'Color', [0 0.55 0.2], 'MarkerFaceColor', [0 0.55 0.2], 'MarkerSize', 8, 'DisplayName', 'Ponto de Quebra');
plot([0 0], [w_pc_orig -w_pc_orig], 's', 'Color', [0.55 0 0.65], 'MarkerFaceColor', [0.55 0 0.65], 'MarkerSize', 8, 'DisplayName', 'Cruzamento Eixo j\omega');

for i = 1:length(ang_assint)
    ang = deg2rad(ang_assint(i));
    xa = [sigma_a, sigma_a + 35 * cos(ang)];
    ya = [0, 35 * sin(ang)];
    if i == 1
        plot(xa, ya, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2, 'DisplayName', 'Assíntotas');
    else
        plot(xa, ya, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2, 'HandleVisibility', 'off');
    end
end

text(sigma_a, -1.2, sprintf('Centroide (%.2f)', sigma_a), 'HorizontalAlignment', 'center', 'FontSize', 10);
text(s_break, 1.2, sprintf('Quebra (%.2f, K=%.2f)', s_break, K_break), 'HorizontalAlignment', 'center', 'Color', [0 0.55 0.2], 'FontSize', 10);
text(0.45, w_pc_orig, sprintf('j%.2f (K_{cr}=%.0f)', w_pc_orig, Kc), 'Color', [0.55 0 0.65], 'FontSize', 10);
text(0.45, -w_pc_orig, sprintf('-j%.2f (K_{cr}=%.0f)', w_pc_orig, Kc), 'Color', [0.55 0 0.65], 'FontSize', 10);

xlim([-25 5]); ylim([-18 18]);
xlabel('Eixo Real (s^{-1})');
ylabel('Eixo Imaginário (rad/s)');
legend('Location', 'northwest');
grid on;
exportgraphics(f1, 'item_a_LGR.png', 'Resolution', 300);

f2 = figure('Color', 'w', 'Position', [140 120 860 680]);
theme(f2, 'light');
w_a = logspace(-1, 2.4, 2500);
[mag_a, ph_a] = bode(G, w_a);
mag_a_dB = 20 * log10(squeeze(mag_a));
ph_a_deg = unwrap(squeeze(ph_a) * pi/180) * 180/pi;
if ph_a_deg(1) > 0
    ph_a_deg = ph_a_deg - 360;
end

ax1 = subplot(2, 1, 1);
semilogx(w_a, mag_a_dB, '-', 'Color', [0 0.28 0.72], 'LineWidth', 2); hold on;
yline(0, '--', 'Color', [0.45 0.45 0.45]);
plot(w_cg_orig, 0, 'o', 'Color', [0.8 0 0], 'MarkerFaceColor', [0.8 0 0], 'MarkerSize', 7);
text(w_cg_orig * 1.18, 9, sprintf('\\omega_{cg} = %.2f rad/s (0 dB)', w_cg_orig), 'Color', [0.8 0 0], 'FontSize', 10);
plot([w_cf_orig w_cf_orig], [mag_wcf_dB 0], '-', 'Color', [0.55 0 0.65], 'LineWidth', 2);
plot(w_cf_orig, mag_wcf_dB, 's', 'Color', [0.55 0 0.65], 'MarkerFaceColor', [0.55 0 0.65], 'MarkerSize', 7);
text(w_cf_orig * 1.18, mag_wcf_dB / 2, sprintf('MG = %.2f dB', MG_orig_dB), 'Color', [0.55 0 0.65], 'FontSize', 10);
xlim([0.1 250]); ylim([-100 40]);
ylabel('Magnitude (dB)');
grid on;

ax2 = subplot(2, 1, 2);
semilogx(w_a, ph_a_deg, '-', 'Color', [0 0.28 0.72], 'LineWidth', 2); hold on;
yline(-180, '--', 'Color', [0.45 0.45 0.45]);
plot([w_cg_orig w_cg_orig], [-180 phase_wcg], '-', 'Color', [0.8 0 0], 'LineWidth', 2);
plot(w_cg_orig, phase_wcg, 'o', 'Color', [0.8 0 0], 'MarkerFaceColor', [0.8 0 0], 'MarkerSize', 7);
text(w_cg_orig * 1.18, (-180 + phase_wcg) / 2, sprintf('MF = %.2f^{\\circ}', MF_orig), 'Color', [0.8 0 0], 'FontSize', 10);
plot(w_cf_orig, -180, 's', 'Color', [0.55 0 0.65], 'MarkerFaceColor', [0.55 0 0.65], 'MarkerSize', 7);
text(w_cf_orig * 1.18, -170, sprintf('\\omega_{cf} = %.2f rad/s (-180^{\\circ})', w_cf_orig), 'Color', [0.55 0 0.65], 'FontSize', 10);
xlim([0.1 250]); ylim([-278 -80]);
xlabel('Frequência (rad/s)');
ylabel('Fase (graus)');
grid on;
linkaxes([ax1, ax2], 'x');
exportgraphics(f2, 'item_a_Bode.png', 'Resolution', 300);

z_av = 1.5;
p_av = 2.5;
alpha_av = z_av / p_av;
phi_m = asind((1 - alpha_av) / (1 + alpha_av));
wm = sqrt(z_av * p_av);

G_av = G * tf([1 z_av], [1 p_av]);
[~, ~, wcf_av, ~] = margin(G_av);
[mag_av, ~] = bode(G_av, wcf_av);

MG_alvo = 30.80;
Kc_b = 10^(-MG_alvo / 20) / mag_av;

beta_at = Kv_des / (Kc_b * alpha_av * Kv_orig);
z_at = 0.10;
p_at = z_at / beta_at;

Cb = Kc_b * tf([1 z_av], [1 p_av]) * tf([1 z_at], [1 p_at]);
Lb = series(Cb, G);
Tb = feedback(Lb, 1);

Kv_b = dcgain(s * Lb);
[MG_b, MF_b, wcf_b, wcg_b] = margin(Lb);
MG_b_dB = 20 * log10(MG_b);
[mag_wcf_b, ~] = bode(Lb, wcf_b);
[~, ph_wcg_b] = bode(Lb, wcg_b);
mag_wcf_b_dB = 20 * log10(mag_wcf_b);
info_b = stepinfo(Tb);

fprintf('--- ITEM (b) ---\n');
fprintf('alpha = %.2f | phi_m = %.2f deg | wm = %.2f rad/s\n', alpha_av, phi_m, wm);
fprintf('Kc_b = %.4f | beta = %.2f | p_at = %.5f\n', Kc_b, beta_at, p_at);
fprintf('Kv = %.2f s^-1 | MG = %.2f dB (w_cf = %.2f) | MF = %.2f deg (w_cg = %.2f)\n\n', Kv_b, MG_b_dB, wcf_b, MF_b, wcg_b);

f3 = figure('Color', 'w', 'Position', [180 120 860 680]);
theme(f3, 'light');
w_b = logspace(-2.5, 2.4, 3000);
[mag_b, ph_b] = bode(Lb, w_b);
[mag_g, ph_g] = bode(G, w_b);
mag_b_dB = 20 * log10(squeeze(mag_b));
mag_g_dB = 20 * log10(squeeze(mag_g));
ph_b_deg = unwrap(squeeze(ph_b) * pi/180) * 180/pi;
ph_g_deg = unwrap(squeeze(ph_g) * pi/180) * 180/pi;
if ph_b_deg(1) > 0, ph_b_deg = ph_b_deg - 360; end
if ph_g_deg(1) > 0, ph_g_deg = ph_g_deg - 360; end

ax3 = subplot(2, 1, 1);
semilogx(w_b, mag_b_dB, '-', 'Color', [0 0.28 0.72], 'LineWidth', 2, 'DisplayName', 'Compensado C_b(s)G(s)'); hold on;
semilogx(w_b, mag_g_dB, '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.2, 'DisplayName', 'Não Compensado G(s)');
yline(0, ':', 'Color', [0.45 0.45 0.45], 'HandleVisibility', 'off');
plot(wcg_b, 0, 'o', 'Color', [0.8 0 0], 'MarkerFaceColor', [0.8 0 0], 'MarkerSize', 7, 'HandleVisibility', 'off');
text(wcg_b * 1.25, 10, sprintf('\\omega_{cg} = %.2f rad/s (0 dB)', wcg_b), 'Color', [0.8 0 0], 'FontSize', 10);
plot([wcf_b wcf_b], [mag_wcf_b_dB 0], '-', 'Color', [0.55 0 0.65], 'LineWidth', 2, 'HandleVisibility', 'off');
plot(wcf_b, mag_wcf_b_dB, 's', 'Color', [0.55 0 0.65], 'MarkerFaceColor', [0.55 0 0.65], 'MarkerSize', 7, 'HandleVisibility', 'off');
text(wcf_b * 1.20, mag_wcf_b_dB / 2, sprintf('MG = %.2f dB', MG_b_dB), 'Color', [0.55 0 0.65], 'FontSize', 10);
xlim([10^-2.5 250]); ylim([-100 70]);
ylabel('Magnitude (dB)');
legend('Location', 'southwest');
grid on;

ax4 = subplot(2, 1, 2);
semilogx(w_b, ph_b_deg, '-', 'Color', [0 0.28 0.72], 'LineWidth', 2); hold on;
semilogx(w_b, ph_g_deg, '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.2);
yline(-180, '--', 'Color', [0.45 0.45 0.45]);
plot([wcg_b wcg_b], [-180 ph_wcg_b], '-', 'Color', [0.8 0 0], 'LineWidth', 2);
plot(wcg_b, ph_wcg_b, 'o', 'Color', [0.8 0 0], 'MarkerFaceColor', [0.8 0 0], 'MarkerSize', 7);
text(wcg_b * 1.25, (-180 + ph_wcg_b) / 2, sprintf('MF = %.2f^{\\circ}', MF_b), 'Color', [0.8 0 0], 'FontSize', 10);
plot(wcf_b, -180, 's', 'Color', [0.55 0 0.65], 'MarkerFaceColor', [0.55 0 0.65], 'MarkerSize', 7);
text(wcf_b * 1.20, -170, sprintf('\\omega_{cf} = %.2f rad/s (-180^{\\circ})', wcf_b), 'Color', [0.55 0 0.65], 'FontSize', 10);
xlim([10^-2.5 250]); ylim([-278 -80]);
xlabel('Frequência (rad/s)');
ylabel('Fase (graus)');
grid on;
linkaxes([ax3, ax4], 'x');
exportgraphics(f3, 'item_b_Bode_Compensado.png', 'Resolution', 300);

s1 = -0.90 + 0.50j;
s2 = conj(s1);
s3 = -7.00;
P3 = real(poly([s1 s2 s3]));
c2 = P3(2); c1 = P3(3);

s4 = (160 + 28*c2 - 784 - c1) / (28 - c2);
a0 = c2 - 28 - s4;
P4 = real(conv(P3, [1 -s4]));
b1 = (P4(4) - 160 * a0) / 160;
b0 = P4(5) / 160;

Cc = tf([b1 b0], [1 a0]);
Lc = series(Cc, G);
Tc = feedback(Lc, 1);

Kv_c = dcgain(s * Lc);
[MG_c, MF_c] = margin(Lc);
MG_c_dB = 20 * log10(MG_c);
polos_Tc = pole(Tc);
info_c = stepinfo(Tc);

fprintf('--- ITEM (c) ---\n');
fprintf('s4 = %.2f | a0 = %.4f | b1 = %.4f | b0 = %.4f\n', s4, a0, b1, b0);
fprintf('Zero Cc = %.2f | Polo Cc = %.2f\n', -b0/b1, -a0);
fprintf('Kv = %.2f s^-1 | MG = %.2f dB | MF = %.2f deg\n\n', Kv_c, MG_c_dB, MF_c);

f4 = figure('Color', 'w', 'Position', [220 120 840 660]);
theme(f4, 'light');
k_c = unique([0, logspace(-3, 2.5, 4000), 1]);
r_c = rlocus(Lc, k_c);

hold on;
xline(0, '-', 'Color', [0.55 0.55 0.55], 'HandleVisibility', 'off');
yline(0, '-', 'Color', [0.55 0.55 0.55], 'HandleVisibility', 'off');
plot(real(r_c(1,:)), imag(r_c(1,:)), '-', 'Color', [0 0.28 0.72], 'LineWidth', 2, 'DisplayName', 'Ramos LGR de C_c(s)G(s)');
for i = 2:size(r_c, 1)
    plot(real(r_c(i,:)), imag(r_c(i,:)), '-', 'Color', [0 0.28 0.72], 'LineWidth', 2, 'HandleVisibility', 'off');
end
plot(real(pole(Lc)), imag(pole(Lc)), 'rx', 'MarkerSize', 9, 'LineWidth', 2, 'DisplayName', 'Polos de Malha Aberta');
plot(real(zero(Lc)), imag(zero(Lc)), 'bo', 'MarkerSize', 9, 'LineWidth', 2, 'DisplayName', 'Zero de C_c(s)');
plot(real(polos_Tc), imag(polos_Tc), 's', 'Color', [0.55 0 0.65], 'MarkerFaceColor', [0.55 0 0.65], 'MarkerSize', 8, 'DisplayName', 'Polos Alocados em MF (K=1)');

text(real(s1) + 0.3, imag(s1) + 1.1, sprintf('s_{1,2} = %.2f \\pm j%.2f', real(s1), imag(s1)), 'Color', [0.55 0 0.65], 'FontSize', 9.5);
text(s3, 1.3, sprintf('s_3 = %.2f', s3), 'HorizontalAlignment', 'center', 'Color', [0.55 0 0.65], 'FontSize', 9.5);
text(s4, 1.3, sprintf('s_4 = %.2f', s4), 'HorizontalAlignment', 'center', 'Color', [0.55 0 0.65], 'FontSize', 9.5);
text(-b0/b1 - 1.7, -1.7, sprintf('Zero (%.2f)', -b0/b1), 'HorizontalAlignment', 'right', 'Color', [0 0.28 0.72], 'FontSize', 9.5);
text(-a0 + 0.7, -2.5, sprintf('Polo C_c (%.2f)', -a0), 'HorizontalAlignment', 'left', 'Color', [0.8 0 0], 'FontSize', 9.5);

xlim([-27 5]); ylim([-14 14]);
xlabel('Eixo Real (s^{-1})');
ylabel('Eixo Imaginário (rad/s)');
legend('Location', 'northwest');
grid on;
exportgraphics(f4, 'item_c_LGR_Alocacao_Polos.png', 'Resolution', 300);

s1_pid = -0.55;
s2_pid = -0.85;
s3_pid = -8.00;
s4_pid = -28.0 - (s1_pid + s2_pid + s3_pid);

P4_pid = real(poly([s1_pid s2_pid s3_pid s4_pid]));
Kd = (P4_pid(3) - 160) / 160;
Kp = P4_pid(4) / 160;
Ki = P4_pid(5) / 160;
Ti = Kp / Ki;
Td_c = Kd / Kp;

Cpid = tf([Kd Kp Ki], [1 0]);
Lpid = series(Cpid, G);
Td = feedback(Lpid, 1);

[MG_d, MF_d] = margin(Lpid);
info_d = stepinfo(Td);
zeros_pid = roots([Kd Kp Ki]);

fprintf('--- ITEM (d) ---\n');
fprintf('Kp = %.4f | Ki = %.4f | Kd = %.4f (Ti = %.2f s, Td = %.2f s)\n', Kp, Ki, Kd, Ti, Td_c);
fprintf('Zeros PID = %.2f e %.2f | MF = %.2f deg\n\n', zeros_pid(1), zeros_pid(2), MF_d);

A = [0    1    0;
     0    0    1;
     0 -160  -28];
B = [0; 0; 1];
C = [160 0 0];
D = 0;

Mc = ctrb(A, B);
polos_e = [s1 s2 -12.0];
P3_e = real(poly(polos_e));

Ksf = [P3_e(4), P3_e(3) - 160, P3_e(2) - 28];
K_place = place(A, B, polos_e);

A_mf = A - B * Ksf;
Nr = -1 / (C * (A_mf \ B));

sys_e = ss(A_mf, B * Nr, C, D);
info_e = stepinfo(sys_e);

fprintf('--- ITEM (e) ---\n');
fprintf('det(Mc) = %.2f | posto(Mc) = %d\n', det(Mc), rank(Mc));
fprintf('K = [%.2f  %.2f  %.2f] | place = [%.2f  %.2f  %.2f]\n', Ksf, K_place);
fprintf('Nr = %.4f\n\n', Nr);

ess_b = abs(1 - dcgain(Tb));
ess_c = abs(1 - dcgain(Tc));
ess_d = abs(1 - dcgain(Td));
ess_e = abs(1 - dcgain(sys_e));

fprintf('--- ITEM (f) ---\n');
fprintf('Controlador | tr (s) | Mp (%%) | ts (s) | ess | Kv\n');
fprintf('(b) Freq.   |  %.2f  |  %.2f  |  %.2f | %.2f | %.2f\n', info_b.RiseTime, info_b.Overshoot, info_b.SettlingTime, ess_b, Kv_b);
fprintf('(c) Polos   |  %.2f  |  %.2f  |   %.2f | %.2f | %.2f\n', info_c.RiseTime, info_c.Overshoot, info_c.SettlingTime, ess_c, Kv_c);
fprintf('(d) PID     |  %.2f  | %.2f  |   %.2f | %.2f | Inf\n', info_d.RiseTime, info_d.Overshoot, info_d.SettlingTime, ess_d);
fprintf('(e) Estados |  %.2f  |  %.2f  |   %.2f | %.2f | N/A\n', info_e.RiseTime, info_e.Overshoot, info_e.SettlingTime, ess_e);

t = 0:0.02:28;
[yb, tb] = step(Tb, t);
[yc, tc] = step(Tc, t);
[yd, td] = step(Td, t);
[ye, te] = step(sys_e, t);

f5 = figure('Color', 'w', 'Position', [260 120 900 580]);
theme(f5, 'light');
hold on;
fill([0 28 28 0], [0.98 0.98 1.02 1.02], [0.92 0.94 0.98], 'EdgeColor', 'none', 'DisplayName', 'Faixa de Acomodação (\pm2%)');
yline(1.0, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, 'DisplayName', 'Referência (Degrau Unitário)');
plot(tb, yb, '-',  'Color', [0 0.28 0.72],  'LineWidth', 2, 'DisplayName', '(b) Domínio da Frequência (Avanço-Atraso)');
plot(tc, yc, '--', 'Color', [0.82 0.1 0.1], 'LineWidth', 2, 'DisplayName', '(c) Alocação de Polos (FT/LGR)');
plot(td, yd, '-.', 'Color', [0 0.55 0.22],  'LineWidth', 2, 'DisplayName', '(d) Controlador PID');
plot(te, ye, ':',  'Color', [0.55 0 0.65],  'LineWidth', 2.4, 'DisplayName', '(e) Realimentação de Estado');

legend('Location', 'southeast');
xlabel('Tempo (s)');
ylabel('Amplitude y(t)');
xlim([0 28]); ylim([0 1.18]);
grid on;
exportgraphics(f5, 'item_f_Comparacao_Degrau.png', 'Resolution', 300);
