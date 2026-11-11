function plotMinMaxShade(xx, yy, yy_min, yy_max, cstr, color, leg_name)

   if nargin < 5
       color = cstr(1);
       leg_name = '';
   end

   % 1. Create Sample Data

        
      %xx = 1:length(yy);

      % 2. Plot shaded region using patch
      patch([xx, fliplr(xx)], [yy_min, fliplr(yy_max)], color, ...
            'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off'); % 'b' is blue, 0.2 is transparency
      hold on;

      % 3. Plot the central line
      if(isempty(leg_name))
          plot(xx, yy, cstr, 'Color', color, 'LineWidth', 2);
      else
        plot(xx, yy, cstr, 'Color', color, 'LineWidth', 2, 'DisplayName', leg_name);
      end
      %grid on;

end