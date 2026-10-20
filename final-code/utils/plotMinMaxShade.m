function plotMinMaxShade(yy, yy_min, yy_max, cstr)

   % 1. Create Sample Data
      xx = 1:length(yy);

      % 2. Plot shaded region using patch
      patch([xx, fliplr(xx)], [yy_min, fliplr(yy_max)], cstr, ...
            'FaceAlpha', 0.2, 'EdgeColor', 'none'); % 'b' is blue, 0.2 is transparency
      hold on;

      % 3. Plot the central line
      plot(xx, yy, cstr, 'LineWidth', 2);
      grid on;

end