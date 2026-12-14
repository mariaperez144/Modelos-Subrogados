%FUNCIÓN BASE RADIAL
function [f] = base_radial(X,c, sigma, tipo)
%X es la matriz de diseño inicial
%c es el centro
% sigma: parámetro de suavidad
%tipo: tipo de función radial 
% Calcular la distancia entre cada punto en X y el centro c
r = sqrt(sum((X - c).^2, 2));
% Evaluar la función radial según el tipo especificado
switch tipo
    case 'gaussiana'
        f = exp(- (r.^2) / (2 * sigma^2));
    case 'multicuadratica'
        f = sqrt(r.^2 + sigma^2);
    case 'inversa'
        f = 1 ./ sqrt(r + sigma);
    case 'lineal'
        f = r;
    case 'cubica'
        f = r.^3;
     case 'tps' % thin plate spline
        f = zeros(size(r));
        rp = r > 0;
        f(rp) = (r(rp).^2) .* log(r(rp));
    otherwise
        error('Tipo de función radial no reconocido.');
end
