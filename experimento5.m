%% EXPERIMENTO 5: CUANTIFICACIÓN DE INCERTIDUMBRE EN OPTIMIZACIÓN (ACKLEY 2D + BOOTSTRAP)
clear all
clc

% 1. Definición de la función objetivo real de Test (Ackley 2D)
g = @(x) -20 * exp(-0.2 * sqrt(0.5 * (x(:,1).^2 + x(:,2).^2))) ...
         - exp(0.5 * (cos(2*pi*x(:,1)) + cos(2*pi*x(:,2)))) + 20 + exp(1);
limite_inferior = -2; 
limite_superior = 2;
L = limite_superior - limite_inferior;

% Mínimo de referencia exacto
x_opt_real = [0, 0];
f_opt_real = 0;

fprintf('========================================================================\n');
fprintf('--- EXPERIMENTO 5: SELECCIÓN Y ROBUSTEZ MEDIANTE BOOTSTRAP 2D (ACKLEY) ---\n');
fprintf('Mínimo Real de Referencia: x* = [0, 0] | g(x*) = 0\n');
fprintf('========================================================================\n\n');

% Parámetros fijos del experimento
nivel_ruido = 0.5;
lambda = 1e-4;   % Parámetro de suavizado contra el ruido
B = 50;          % Número de réplicas Bootstrap
rng(42);         

% 2. Generación de la malla y la nube de evaluaciones originales con ruido
s_lado = 8; % Malla 64 puntos de diseño 
[X1, X2] = meshgrid(linspace(limite_inferior, limite_superior, s_lado));
x_original = [X1(:), X2(:)]; 
y_exacta = g(x_original);
y_ruido_original = y_exacta + nivel_ruido * randn(size(y_exacta));

% Matrices para guardar los resultados de cada réplica bootstrap
minimos_B = zeros(B, 2);
f_min_B = zeros(B, 1);

options_opt = optimset('TolX', 1e-6, 'TolFun', 1e-6, 'Display', 'off');

% 3. BUCLE BOOTSTRAP (Remuestreo con reemplazo)
fprintf('Ejecutando %d réplicas Bootstrap sobre la superficie de Ackley...\n', B);
for b = 1:B
    % Generamos índices aleatorios con reemplazo usando 'datasample'
    idx_boot = datasample(1:length(y_ruido_original), length(y_ruido_original))';
    x_boot = x_original(idx_boot, :);
    y_boot = y_ruido_original(idx_boot);
    
    % Matriz de diseño Trigonométrica 2D adaptada al dominio L
    X_design = [0.5 * ones(size(x_boot, 1), 1), ...
                sin((2*pi*(x_boot(:,1)-limite_inferior))/L), cos((2*pi*(x_boot(:,1)-limite_inferior))/L), ...
                sin((2*pi*(x_boot(:,2)-limite_inferior))/L), cos((2*pi*(x_boot(:,2)-limite_inferior))/L)];
            
    n_vars = size(X_design, 2);
    theta = (X_design'*X_design + lambda * eye(n_vars)) \ (X_design'*y_boot);
    
    % Definición de la función anónima del subrogado 2D para optimizar
    f_sub_2d = @(x) theta(1)*0.5 + theta(2)*sin((2*pi*(x(1)-limite_inferior))/L) + theta(3)*cos((2*pi*(x(1)-limite_inferior))/L) ...
                                 + theta(4)*sin((2*pi*(x(2)-limite_inferior))/L) + theta(5)*cos((2*pi*(x(2)-limite_inferior))/L);
                             
    x_start = [0.15, -0.15]; 
    [x_opt_sub, f_val_sub] = fminsearch(f_sub_2d, x_start, options_opt);
    
    minimos_B(b, :) = x_opt_sub;
    f_min_B(b) = f_val_sub;
end

% 4. Cálculo de Intervalos de Confianza 
ic_x1 = percentile(minimos_B(:,1), [2.5, 97.5]);
ic_x2 = percentile(minimos_B(:,2), [2.5, 97.5]);

% IMPRESIÓN DE LA TABLA FORMAL POR CONSOLA
fprintf('\n--- RESULTADOS ESTADÍSTICOS DEL BOOTSTRAP 2D (ACKLEY) ---\n');
fprintf('%-15s %-15s %-15s %-15s\n', 'Variable', 'Media Hallada', 'Percentil 2.5%', 'Percentil 97.5%');
fprintf('%-15s %-15.6f %-15.6f %-15.6f\n', 'Coordenada x1*', mean(minimos_B(:,1)), ic_x1(1), ic_x1(2));
fprintf('%-15s %-15.6f %-15.6f %-15.6f\n', 'Coordenada x2*', mean(minimos_B(:,2)), ic_x2(1), ic_x2(2));
fprintf('%-15s %-15.6f %-15.6f %-15.6f\n', 'Imagen f_sub*', mean(f_min_B), percentile(f_min_B, 2.5), percentile(f_min_B, 97.5));
fprintf('========================================================================\n');

%% 5. GRÁFICA DE DISPERSIÓN DE INCERTIDUMBRE (SCATTER PLOT)
figure(1);
clf;
% Dibujamos las curvas de nivel de la función real de Ackley de fondo
[X_mesh1, X_mesh2] = meshgrid(linspace(limite_inferior, limite_superior, 200));
Z_real = -20 * exp(-0.2 * sqrt(0.5 * (X_mesh1.^2 + X_mesh2.^2))) ...
         - exp(0.5 * (cos(2*pi*X_mesh1) + cos(2*pi*X_mesh2))) + 20 + exp(1);
contour(X_mesh1, X_mesh2, Z_real, 15, 'LineWidth', 0.8); hold on;

% Pintamos los mínimos dispersos encontrados por cada una de las 50 réplicas Bootstrap (LÍNEAS DE MODELO LIMPIAS)
plot(minimos_B(:,1), minimos_B(:,2), 'r.', 'MarkerSize', 12);

% Pintamos el mínimo real de referencia constante como un punto estrella grande
plot(x_opt_real(1), x_opt_real(2), 'kp', 'MarkerFaceColor', 'y', 'MarkerSize', 14, 'LineWidth', 1.5);

title('Nube de Mínimos Estimados por Bootstrap 2D (Ackley)', 'FontSize', 16);
xlabel('Coordenada x_1'); ylabel('Coordenada x_2');
set(gca, 'FontSize', 14); % Tamaño de letra de los ejes aumentado
legend('Curvas de Nivel Reales (Ackley)', 'Óptimos Bootstrap ', 'Mínimo Real (0,0)', 'Location', 'southoutside', 'FontSize', 14);
grid on; hold off;
exportgraphics(gcf, 'exp5_bootstrap_ackley.png','Resolution',600);

%% FIGURA 2: SUPERFICIE 3D DE LA FUNCIÓN REAL CON GRADIENTE Y CONTORNOS EN LA BASE
figure(2);
clf;

surf(X_mesh1, X_mesh2, Z_real, 'EdgeColor', 'none'); 
hold on;

z_min = min(Z_real(:));
z_max = max(Z_real(:));
offset_suelo = z_min - 0.05 * (z_max - z_min); % Un pelín por debajo del mínimo para que no solape

[~, hContour] = contour(X_mesh1, X_mesh2, Z_real, 15, 'LineWidth', 1);
hContour.ContourZLevel = offset_suelo; 

colormap(jet);        
shading interp;        
colorbar;             

% Ajustamos los límites de los ejes
xlim([limite_inferior, limite_superior]);
ylim([limite_inferior, limite_superior]);
zlim([offset_suelo, z_max]);

title('Superficie Tridimensional de la Función de Ackley Real', 'FontSize', 16, 'FontWeight', 'bold');
xlabel('X', 'FontSize', 14);
ylabel('Y', 'FontSize', 14);
zlabel('g(X,Y)', 'FontSize', 14);
set(gca, 'FontSize', 14);

view(-35, 45); 
grid on;
hold off;

% Exportamos la imagen con alta resolución para Overleaf
exportgraphics(gcf, 'exp5_ackley_real_3d.png','Resolution',600,'Width',800,'Height',700,Units='pixels');
%% FIGURA 2: SUPERFICIE 3D DE LA FUNCIÓN REAL CON SURFC (ESTILO EXPERIMENTO 3)
figure(2);
clf;

surfc(X_mesh1, X_mesh2, Z_real, 'EdgeColor', 'none'); 
hold on;

% Pintamos el mínimo real de referencia constante como una bola roja grande 
plot3(x_opt_real(1), x_opt_real(2), f_opt_real, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 10);

title('Superficie Tridimensional de la Función de Ackley Real', 'FontSize', 16);
xlabel('X', 'FontSize', 16); 
ylabel('Y', 'FontSize', 16); 
zlabel('g(X,Y)', 'FontSize', 16);

colorbar; 
colormap('jet'); 
grid on; 
view(-35, 45); 
hold off;

exportgraphics(gcf, 'exp5_ackley_real_3d.png','Resolution',600,'Width',800,'Height',700,Units='pixels');
function p_val = percentile(vector, percents)
    sorted_v = sort(vector);
    n = length(vector);
    idx = round(percents / 100 * n);
    idx(idx < 1) = 1; idx(idx > n) = n;
    p_val = sorted_v(idx);
end