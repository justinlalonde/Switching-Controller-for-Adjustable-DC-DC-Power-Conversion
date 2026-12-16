function [magOut, phaseOut, wOut] = mybode(sys, w)
%MYBODE  Drop-in replacement for bode() that avoids the broken
%   bodeplot/BodePlot chart object currently failing in this MATLAB
%   Online instance (R2026a). Uses bode()'s data-only mode, which works
%   fine, and plots the result manually with plain figure/subplot.
%
%   MYBODE(SYS) plots the Bode magnitude and phase of the SISO dynamic
%   system SYS, just like bode(SYS) would if bodeplot weren't broken.
%
%   MYBODE(SYS, W) uses the frequency vector/range W (rad/s), same as
%   bode(SYS, W).
%
%   [MAG, PHASE, W] = MYBODE(...) returns the data instead of plotting,
%   mirroring the [mag,phase,wout] = bode(sys) output syntax. MAG and
%   PHASE are returned as plain vectors (already squeezed) for SISO
%   systems.
%
%   Notes:
%   - Currently supports SISO systems only. For MIMO systems, extend the
%     plotting section to loop over input/output pairs.
%   - Once MathWorks fixes the underlying bodeplot bug, you can safely
%     go back to using bode()/bodeplot() directly.
%
%   Example:
%       H = tf([1 0.1 7.5],[1 0.12 9 0 0]);
%       mybode(H)                 % plots, just like bode(H)
%       [m,p,w] = mybode(H);      % returns data, no plot

    if nargin < 2
        [mag, phase, wout] = bode(sys);
    else
        [mag, phase, wout] = bode(sys, w);
    end

    mag = squeeze(mag);
    phase = squeeze(phase);

    if nargout == 0
        figure
        subplot(2,1,1)
        semilogx(wout, 20*log10(mag))
        grid on
        ylabel('Magnitude (dB)')
        title('Bode Diagram')

        subplot(2,1,2)
        semilogx(wout, phase)
        grid on
        ylabel('Phase (deg)')
        xlabel('Frequency (rad/s)')
    else
        magOut = mag;
        phaseOut = phase;
        wOut = wout;
    end
end
