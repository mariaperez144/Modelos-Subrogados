%% EXPERIMENTO 6: ANÁLISIS DE PROCESOS GAUSSIANOS EN 1D (TODAS LAS GRÁFICAS)
clear all
clc
% 1. Definición de la función objetivo  
g = @(x) 1 + (x.^2)/4000 - cos(x);
limite_inferior = -5; 
limite_superior = 5;
x_opt_real = 0;
f_opt_real = g(x_opt_real); % Su valor real es 0

fprintf('========================================================================\n');
fprintf('--- EXPERIMENTO 6: OPTIMIZACIÓN CON MODELOS PROBABILÍSTICOS (GPR 1D) ---\n');
fprintf('========================================================================\n\n');

% Parámetros 
nivel_ruido = 0.2;
rng(123); 
x_plot = linspace(limite_inferior, limite_superior, 300)';
y_real_plot = g(x_plot);

lista_s = [10, 35]; 
kernels = {'SquaredExponential', 'Matern52', 'Matern32'};
options_opt = optimset('TolX', 1e-9, 'TolFun', 1e-9, 'Display', 'off');

num_grafica = 1;

for ns = 1:length(lista_s)
    s = lista_s(ns); 
    
    x_sample = linspace(limite_inferior, limite_superior, s)';
    y_sample = g(x_sample) + nivel_ruido * randn(size(x_sample));
    
    fprintf('--- ESTUDIO PARA TAMAÑO DE MUESTRA s = %d ---\n', s);
    fprintf('%-25s %-18s %-18s\n', 'Tipo de Kernel (GPR)', 'Mínimo Hallado x*', 'Error Absoluto f');
    
    % Bucle para recorrer los tipos de Kernel
    for nk = 1:length(kernels)
        
        % Ajustar el Modelo Subrogado Probabilístico 
        gpr_model = fitrgp(x_sample, y_sample, 'KernelFunction', kernels{nk}, 'Standardize', true);
        
        f_sub_gpr = @(x) predict(gpr_model, x);
        
        [x_opt_sub, ~] = fminbnd(f_sub_gpr, limite_inferior, limite_superior, options_opt);
        
        err_abs_f = abs(g(x_opt_sub) - f_opt_real);        

        fprintf('%-25s %-18.6f %-18.6e\n', kernels{nk}, x_opt_sub, err_abs_f);
        
        % --- SECCIÓN DE GENERACIÓN DE GRÁFICAS AUTOMÁTICA (AHORA PARA TODOS) ---
        figure(num_grafica); clf;
        
        % PREDICT del modelo para obtener la media y la desviación tipica
        [y_pred, y_sd] = predict(gpr_model, x_plot);
        
        % Creamos los vectores para rellenar la banda de incertidumbre 
        x_mesh = [x_plot; flipud(x_plot)];
        y_mesh = [y_pred - 2*y_sd; flipud(y_pred + 2*y_sd)];
        
        % 1. Dibujamos la banda de incertidumbre 
        fill(x_mesh, y_mesh, [0.85 0.92 1.0], 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on;
        
        % 2. Dibujamos la curva de la función real original ( discontinua)
        plot(x_plot, y_real_plot, 'k--', 'LineWidth', 2);
        
        % 3. Dibujamos la curva media estimada por el GPR (continua)
        plot(x_plot, y_pred, 'b-', 'LineWidth', 2);
        
        % 4. Pintamos las evaluaciones ruidosas 
        plot(x_sample, y_sample, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
        
        % 5. Marcamos el mínimo encontrado por el subrogado 
        plot(x_opt_sub, f_sub_gpr(x_opt_sub), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 10);
        
        title(sprintf('GPR (%s) con s = %d', kernels{nk}, s), 'FontSize', 15);
        xlabel('X', 'FontSize', 16); ylabel('Y', 'FontSize', 16);
        set(gca, 'FontSize', 14);
        
        legend('Banda de Incertidumbre (\pm2\sigma)', 'Griewank Real', 'Media GPR (\mu)', ...
               'Datos con Ruido', 'Mínimo Hallado \hat{x}^*', 'Location', 'southoutside', 'FontSize', 14);
        grid on; hold off;
        
        nombre_fichero = sprintf('exp6_gpr_s%d_%s.png', s, kernels{nk});
        exportgraphics(gcf, nombre_fichero, 'Resolution', 600, 'Width', 800, 'Height', 700, Units='pixels');
        
        num_grafica = num_grafica + 1;
    end
    fprintf('------------------------------------------------------------------------\n\n');
end