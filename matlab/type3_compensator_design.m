%% Type-III compensator design for the synchronous voltage-mode buck
% Justin Lalonde - Switching Controller for Adjustable DC-DC Power Conversion
%
% What this script does
%   1. Builds the plant (duty cycle -> Vout, with the RC damper) as a 3rd-order
%      state-space model, divided by the PWM ramp amplitude Vm.
%   2. Places the Type-III compensator poles/zeros by hand (targets below), sets
%      the gain so that the loop crosses 0 dB at fc_target for the WORST-CASE load
%      (CCM boundary, 155 mA), then converts the result to R1-R3 / C1-C3
%      (TI SLVA662 notation, op-amp inverting configuration).
%   3. Checks phase / gain margin for the worst case and for a sweep of loads,
%      then looks at the closed-loop step response and poles.
%
% Needs only this script plus the two helpers mybode.m and mypzmap.m (replacements
% for bode() / pzmap(), MATLAB Online workaround) in the same folder.
% Figures are saved as PNG in the current folder; nothing else is written.
%
% NOTE (see README, "Compensator Design (MATLAB)"): the loop matches the Phase 2
%   schematic. The feedback resistor R12 (R1 here) goes straight into the op-amp
%   inverting input, which is a virtual ground for AC, so the resistor to GND (R4)
%   does not enter the loop gain and there is no divider factor in L(s).
%   Vm = 10 V is a design target: R7/R8 (ramp gain stage U4B) must be set to get it.

clear; clc; close all;
s = tf('s');
saveFigs = true;                    % save PNGs in the current folder (relative path)

%% ---------------- Parameters ----------------
R_L   = 0.04;       % inductor DCR (ohm)
Lval  = 47e-6;      % H
Cval  = 66e-6;      % F  (3 x 22 uF)
Vg    = 12;         % input voltage (V)
Vm    = 10;         % PWM ramp amplitude (V): design target, set with R7/R8 (U4B gain)
Rd    = 0.92;       % damper resistor (ohm)
Cd    = 220e-6;     % damper capacitor (F)
ESR_cd = 0.082;     % ESR of damper capacitor (ohm)
Rd_total = Rd + ESR_cd;

I_worst = 0.155;               % CCM boundary current (A)
R_worst = 5 / I_worst;         % equivalent load resistance (ohm)

% Design targets (Hz)
fc_target = 1200;
fz1 = 600;   fz2 = 1000;       % compensator zeros
fp1 = 3600;  fp2 = 5400;       % compensator poles (fp2 also rolls off before fsw/10)

R1_comp = 10e3;                % compensator input resistor (SLVA662 "R1"), R12 on the schematic

% Feedback resistor to GND at the op-amp inverting input (R4 on the schematic).
% It only sets the DC relation Vout = Vref*(1 + R1_comp/R_gnd), not the loop gain.
R_gnd = 27e3;
fprintf('DC gain Vout/Vref = %.2f -> max Vout = %.2f V for Vref = 3.3 V (Vref = %.2f V needed for 5 V)\n', ...
    1 + R1_comp/R_gnd, 3.3*(1 + R1_comp/R_gnd), 5/(1 + R1_comp/R_gnd));

%% ---------------- Plant ----------------
buildPlant = @(R) buildDampedPlant(R_L, Lval, Cval, R, Rd_total, Cd, Vg) / Vm;
Gplant_worst = buildPlant(R_worst);

fprintf('LC resonance (undamped): %.0f Hz\n', 1/(2*pi*sqrt(Lval*Cval)));

figure('Color','w'); mybode(Gplant_worst); title('Plant, worst case (155 mA)');
if saveFigs, exportFig(gcf, 'matlab_plant_bode'); end

%% ---------------- Type-III design ----------------
wc  = 2*pi*fc_target;
wz1 = 2*pi*fz1;  wz2 = 2*pi*fz2;
wp1 = 2*pi*fp1;  wp2 = 2*pi*fp2;

% Normalised compensator shape: integrator, 2 zeros, 2 poles, unity "K"
Hproto = (1 + s/wz1)*(1 + s/wz2) / (s*(1 + s/wp1)*(1 + s/wp2));

% Gain so that |L(jwc)| = 1 at the worst case
mH = abs(evalfr(Hproto,      1j*wc));
mG = abs(evalfr(Gplant_worst, 1j*wc));
K  = 1/(mH*mG);

% Component values (SLVA662): R3,C2 give zero 1 / pole 1 ; R2,C1,C3 give zero 2 / pole 2
R3 = R1_comp*wz1/(wp1 - wz1);
C2 = 1/(R3*wp1);
R2 = R1_comp*K*(1/wz2 + 1/wp2);
C1 = 1/(R2*wz2);
C3 = 1/(R2*wp2);

fprintf('\nK  = %.2f\nR1 = %.0f ohm (fixed)\nR2 = %.0f ohm\nR3 = %.0f ohm\n', K, R1_comp, R2, R3);
fprintf('C1 = %.2f nF\nC2 = %.2f nF\nC3 = %.2f nF\n', C1*1e9, C2*1e9, C3*1e9);

% Physical compensator transfer function
num = (s*C2*(R1_comp + R3) + 1) * (s*C1*R2 + 1);
den = (s*R1_comp*(C1 + C3)) * (s*C2*R3 + 1) * (s*R2*C3 + 1);
Hcomp_phys = num/den;

figure('Color','w'); mybode(Hcomp_phys); title('Type-III compensator');
if saveFigs, exportFig(gcf, 'matlab_compensator_bode'); end

%% ---------------- Margins, worst case ----------------
L_worst = Hcomp_phys * Gplant_worst;
[Gm, Pm, Wcg, Wcp] = margin(L_worst);
fprintf('\nWorst case (%.0f mA): PM = %.1f deg @ %.0f Hz, GM = %.1f dB @ %.0f Hz\n', ...
    I_worst*1e3, Pm, Wcp/(2*pi), 20*log10(Gm), Wcg/(2*pi));
% NOTE: margin() reports the lowest-frequency-margin crossing it finds.
% |L| stays near 0 dB from ~0.4 to ~3 kHz, so there are several 0 dB crossings
% (about 0.37, 1.2 and 3.1 kHz); read the Bode plot, not only this number.

figure('Color','w'); mybode(L_worst); title('Open loop L(s), worst case');
if saveFigs, exportFig(gcf, 'matlab_open_loop_bode'); end

%% ---------------- Load sweep ----------------
I_list = [0.155 0.2 0.3 0.5 0.8 1.0 1.5];
fprintf('\n  I (mA)   PM (deg)   GM (dB)   stable\n');
for k = 1:numel(I_list)
    Lk = Hcomp_phys * buildPlant(5/I_list(k));
    [Gmk, Pmk] = margin(Lk);
    isStable = all(real(pole(feedback(Lk,1))) < 0);
    fprintf('  %6.0f   %8.1f   %7.1f   %d\n', I_list(k)*1e3, Pmk, 20*log10(Gmk), isStable);
end

%% ---------------- Closed loop ----------------
cl = feedback(L_worst, 1);
fprintf('\nClosed-loop poles (worst case):\n'); disp(pole(cl));

figure('Color','w'); step(cl, 8e-3); grid on; title('Closed-loop step response');
if saveFigs, exportFig(gcf, 'matlab_step_response'); end

figure('Color','w'); mypzmap(cl); title('Closed-loop poles / zeros');
if saveFigs, exportFig(gcf, 'matlab_closed_loop_pz'); end

zpk(Gplant_worst), zpk(Hcomp_phys)

%% ---------------- Open-loop startup ringing (no compensator) ----------------
% Duty-cycle step from 0 to D = Vtarget/Vg into a 10 ohm load, averaged model.
% Compares the bare LC filter with the RC damper in place.
R_start  = 10;                 % load (ohm)
Vtarget  = 5;                  % target output (V)
D        = Vtarget / Vg;       % duty cycle step
tStart   = 0:1e-6:10e-3;       % 10 ms window

G_bare   = buildDampedPlant(R_L, Lval, Cval, R_start, 1e9,      Cd, Vg);  % Rd huge = damper disconnected
G_damped = buildDampedPlant(R_L, Lval, Cval, R_start, Rd_total, Cd, Vg);
y_bare   = D * step(G_bare,   tStart);
y_damped = D * step(G_damped, tStart);
Vfinal   = D * dcgain(G_damped);

[pk_b, ib] = max(y_bare);   [pk_d, id] = max(y_damped);
fprintf('\nStartup into %.0f ohm, D = %.3f (final %.2f V):\n', R_start, D, Vfinal);
fprintf('  no damper: peak %.2f V (%.0f %% overshoot) at %.2f ms\n', pk_b, (pk_b/Vfinal-1)*100, tStart(ib)*1e3);
fprintf('  damper   : peak %.2f V (%.0f %% overshoot) at %.2f ms\n', pk_d, (pk_d/Vfinal-1)*100, tStart(id)*1e3);

figure('Color','w');
plot(tStart*1e3, y_bare, 'LineWidth', 1.3); hold on;
plot(tStart*1e3, y_damped, 'LineWidth', 1.3);
yline(Vfinal, 'k--');
grid on; xlabel('Time (ms)'); ylabel('V_{OUT} (V)');
title(sprintf('Open-loop startup, D = %.2f, %.0f \\Omega load', D, R_start));
legend('LC only', 'with RC damper', 'final value', 'Location', 'northeast');
if saveFigs, exportFig(gcf, 'matlab_startup_ringing'); end

%% ---------------- Local functions ----------------
function G = buildDampedPlant(R_L, L, C, R, Rd, Cd, Vg)
% States: iL, vC (output cap), vCd (damper cap). Output: vC. Input: duty d.
    A = [-R_L/L,  -1/L,                0;
          1/C,    -1/(R*C) - 1/(Rd*C), 1/(Rd*C);
          0,       1/(Rd*Cd),         -1/(Rd*Cd)];
    B = [1/L; 0; 0];
    Cmat = [0 1 0];
    G = tf(ss(A, B, Cmat, 0)) * Vg;
end

function styleLight(f)
% Force a white background with black text/axes, whatever the MATLAB theme is
% (MATLAB Online defaults to a dark theme, which exports as black plot areas).
    try, theme(f, 'light'); catch, end              % R2025a+ only, ignored otherwise
    set(f, 'Color', 'w');
    ax = findall(f, 'Type', 'axes');
    for k = 1:numel(ax)
        set(ax(k), 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k', ...
                   'GridColor', [0.15 0.15 0.15], 'MinorGridColor', [0.15 0.15 0.15]);
        set([ax(k).Title; ax(k).XLabel; ax(k).YLabel], 'Color', 'k');
    end
    set(findall(f, 'Type', 'text'), 'Color', 'k');
    lg = findall(f, 'Type', 'legend');
    if ~isempty(lg), set(lg, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k'); end
    % lines that are white/near-white in a dark theme become black
    ln = findall(f, 'Type', 'line');
    for k = 1:numel(ln)
        c = ln(k).Color;
        if isnumeric(c) && all(c > 0.85), ln(k).Color = 'k'; end
    end
end

function exportFig(f, name)
    styleLight(f);
    out = [name '.png'];      % current folder, works on MATLAB Online
    try
        exportgraphics(f, out, 'Resolution', 200, 'BackgroundColor', 'white');
    catch
        saveas(f, out);
    end
end
