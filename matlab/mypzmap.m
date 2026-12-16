function mypzmap(sys, titleStr)
%MYPZMAP  Drop-in replacement for pzmap() that avoids the broken
%   chart-object plotting framework currently failing in this MATLAB
%   Online instance (same underlying issue as bode/bodeplot/stepplot).
%   Uses pole()/zero() (plain data functions, unaffected by the bug)
%   and plots manually.
%
%   MYPZMAP(SYS) plots the poles (x) and zeros (o) of SYS in the
%   complex plane, just like pzmap(SYS) would.
%
%   MYPZMAP(SYS, TITLESTR) adds a custom title.
%
%   Example:
%       H = tf([1 0.1 7.5],[1 0.12 9 0 0]);
%       mypzmap(H, 'Plant poles/zeros')

    p = pole(sys);
    z = zero(sys);

    figure
    plot(real(p), imag(p), 'x', 'MarkerSize', 10, 'LineWidth', 2, 'Color', [0.85 0.1 0.1]);
    hold on
    if ~isempty(z)
        plot(real(z), imag(z), 'o', 'MarkerSize', 10, 'LineWidth', 2, 'Color', [0.1 0.4 0.85]);
    end
    yline(0, 'k:');
    xline(0, 'k:');
    grid on
    xlabel('Real Axis (1/s)');
    ylabel('Imaginary Axis (1/s)');
    if nargin > 1
        title(titleStr)
    else
        title('Pole-Zero Map')
    end
    if ~isempty(z)
        legend('Poles','Zeros','Location','best')
    else
        legend('Poles','Location','best')
    end
end
