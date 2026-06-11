%% EXPERIMENTO 1: CAMBIO DE VARIABLES PARA MISMA FUNCION BASE
clear
clc
close all

% 1. Definición de la función objetivo real 
f = @(x) x .* sin(x) + cos(2*x);
x_lo = 0; 
x_hi = 6;

% Calcular el mínimo global exacto 
options_opt = optimset('TolX', 1e-9, 'TolFun', 1e-9);
[x_opt_real, f_opt_real] = fminbnd(f, x_lo, x_hi, options_opt);

fprintf('--- SOLUCIÓN EXACTA ORIGINAL ---\n');
fprintf('x* real = %.6f\n', x_opt_real);
fprintf('f(x*) real = %.6f\n\n', f_opt_real);

x_plot = linspace(x_lo, x_hi, 200);

%% ESTUDIO 1: Variamos el grado máximo N (puntos fijos s = 10)
grados_N = [1, 3, 5, 8, 10]; 
s_fijo = 10;

x_sample = linspace(x_lo, x_hi, s_fijo)';
y_sample = f(x_sample);

% Almacenamos ceros y graficamos minimos 
errores_Estudio1 = zeros(size(grados_N));
x_opts_Estudio1 = zeros(size(grados_N));

figure(1);
plot(x_plot, f(x_plot), 'k--', 'LineWidth', 2); hold on;
plot(x_sample, y_sample, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
leyenda_N = {'Función Real', 'Puntos Muestreo'};

for i = 1:length(grados_N)
    N = grados_N(i);
    
    X_design = zeros(s_fijo, N + 1);
    for j = 0:N
        X_design(:, j+1) = x_sample.^j;
    end
    
    theta = mod_lin(X_design, y_sample);
    f_sub = @(x) evaluar_polinomio(x, theta);
    
    [x_opt_sub, ~] = fminbnd(f_sub, x_lo, x_hi, options_opt);
    f_real_en_x_sub = f(x_opt_sub)
    
    [x_opt_sub, ~] = fminbnd(f_sub, x_lo, x_hi, options_opt);
    f_real_en_x_sub = f(x_opt_sub);
    % Guardamos los datos para la nueva gráfica
    x_opts_Estudio1(i) = x_opt_sub
    f_opts_sub_Estudio1(i) = f_sub(x_opt_sub)
    errores_Estudio1(i) = abs((f_real_en_x_sub - f_opt_real) / f_opt_real)
    plot(x_plot, arrayfun(f_sub, x_plot), 'LineWidth', 1.5);
    leyenda_N{end+1} = ['Modelo N = ' num2str(N)];
end
title('Estudio 1: Variando Grado N (s=10)',"FontSize",16);
xlabel('x'); ylabel('f(x)');
legend(leyenda_N, 'Location','best', "Fontsize",16); grid on
exportgraphics(gcf, 'exp1_grado.png','Resolution',600,'Width',800,'Height',700,Units='pixels');

% --- COMPARACIÓN DE ERRORES DEL MÍNIMO (ESTUDIO 1) ---
figure(3);
semilogy(grados_N, errores_Estudio1, 'b-o', 'LineWidth', 2, 'MarkerFaceColor', 'b', 'MarkerSize', 8);
title('Estudio 1: Error Relativo en el Mínimo según el Grado N',"FontSize",16);
xlabel('Grado del Polinomio (N)', "FontSize",16);
ylabel('Error Relativo (Escala Logarítmica)',"FontSize",16);
grid on;
exportgraphics(gcf, 'exp1_errorgrado.png','Resolution',600,'Width',800,'Height',700,Units='pixels');
for i = 1:length(grados_N)
    text(grados_N(i), errores_Estudio1(i)*1.5, sprintf('%.2e', errores_Estudio1(i)), 'HorizontalAlignment', 'center');
end


%% ESTUDIO 2: Variar el número de puntos s (grado fijo N = 5)
puntos_s = [6, 10, 20, 50]; 
N_fijo = 5;

errores_Estudio2 = zeros(size(puntos_s));
x_opts_Estudio2 = zeros(size(puntos_s));

figure(2);
plot(x_plot, f(x_plot), 'k--', 'LineWidth', 2); hold on;
leyenda_s = {'Función Real'};

for i = 1:length(puntos_s)
    s = puntos_s(i);
    
    x_sample_s = linspace(x_lo, x_hi, s)';
    y_sample_s = f(x_sample_s);
    
    X_design_s = zeros(s, N_fijo + 1);
    for j = 0:N_fijo
        X_design_s(:, j+1) = x_sample_s.^j;
    end
    
    theta = mod_lin(X_design_s, y_sample_s);
    f_sub = @(x) evaluar_polinomio(x, theta);
    
    [x_opt_sub, ~] = fminbnd(f_sub, x_lo, x_hi, options_opt);
    f_real_en_x_sub = f(x_opt_sub);
    
    [x_opt_sub, ~] = fminbnd(f_sub, x_lo, x_hi, options_opt);
    f_real_en_x_sub = f(x_opt_sub);
    % Guardamos los datos para la nueva gráfica
    x_opts_Estudio2(i) = x_opt_sub
    f_opts_sub_Estudio2(i) = f_sub(x_opt_sub)
    errores_Estudio2(i) = abs((f_real_en_x_sub - f_opt_real) / f_opt_real)
    
    plot(x_plot, arrayfun(f_sub, x_plot), 'LineWidth', 1.5);
    leyenda_s{end+1} = ['Modelo s = ' num2str(s)];

end
title('Estudio 2: Variando Puntos s (N=5)');
xlabel('x'); ylabel('f(x)');
legend(leyenda_s, 'Location', 'best', "FontSize",16); grid on; hold off;
    exportgraphics(gcf, 'exp1_tamaño.png','Resolution',600,'Width',800,'Height',700,Units='pixels');


% --- NUEVA GRÁFICA: COMPARACIÓN DE POSICIÓN X* DEL MÍNIMO (ESTUDIO 2) ---
figure(4);
% Dibujamos la línea del mínimo real como referencia constante
plot([min(puntos_s)-2, max(puntos_s)+2], [x_opt_real, x_opt_real], 'k--', 'LineWidth', 2); hold on;
% Dibujamos las posiciones encontradas por los subrogados
plot(puntos_s, x_opts_Estudio2, 'r-s', 'LineWidth', 2, 'MarkerFaceColor', 'r', 'MarkerSize', 8);
title('Estudio 2: Ubicación del Mínimo Encontrado (x^*) según el número de Puntos s',"FontSize",16);
xlabel('Número de Puntos de Muestreo (s)', "FontSize",16);
ylabel('Posición del Mínimo (x^*)',"FontSize",16);
legend('x^* Real de Referencia', 'x^* del Modelo Subrogado', 'Location', 'best', "FontSize",16);
exportgraphics(gcf, 'exp1_errortamaño.png','Resolution',600,'Width',800,'Height',700,Units='pixels');

grid on; hold off;


%% FUNCIONES AUXILIARES

function y_val = evaluar_polinomio(x, theta)
    y_val = 0;
    for i = 1:length(theta)
        y_val = y_val + theta(i) .* (x.^(i-1));
    end
end