%FUNCIÓN MODELO SUBROGADO LINEAL
function [theta] = mod_lin(X,y)
 % X es la matriz de diseño con el 1 ya incluido
 % y es el vector de las evaluaciones de la función objetivo f en X
 theta = pinv(X)*y;
end