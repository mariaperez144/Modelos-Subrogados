%FUNCION PARA AJUSTE DE FUNCIONES CON RUIDO
function [theta] = noisy(X,y,lambda)
%X es la matriz de diseño
%y es el conjunto de las evaluaciones
%lambda es el parámetro de suavidad
n = size(X,2)
theta = (X'*y)\(X'*X + lambda *eye(n))
end