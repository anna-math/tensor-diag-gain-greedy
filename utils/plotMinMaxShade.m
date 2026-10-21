function plotMinMaxShade(yy, yy_min, yy_max, cstr, color)

   if nargin < 5
       color = cstr(1);
   end

   % 1. Create Sample Data

      xx = 1:length(yy);

      % 2. Plot shaded region using patch
      patch([xx, fliplr(xx)], [yy_min, fliplr(yy_max)], color, ...
            'FaceAlpha', 0.2, 'EdgeColor', 'none'); % 'b' is blue, 0.2 is transparency
      hold on;

      % 3. Plot the central line
      plot(xx, yy, cstr, 'Color', color, 'LineWidth', 2);
      grid on;

end