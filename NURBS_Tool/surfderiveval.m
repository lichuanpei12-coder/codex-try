function skl = surfderiveval (n, p, U, m, q, V, P, u, v, d)
%% Definition of input and output parameters
%=================================================================================================================%
% surfderiveval: Compute the derivatives of a B-spline surface.
%
% usage: skl = surfderiveval (n, p, U, m, q, V, P, u, v, d)
%
%  INPUT:
%        n+1, m+1 = number of control points
%        p, q     = spline order
%        U, V     = knots
%        P        = control points
%        u,v      = evaluation points
%        d        = derivative order
%
%  OUTPUT:
%        skl (k+1, l+1) =  surface differentiated k
%                          times in the u direction and l
%                          times in the v direction
%
% Adaptation of algorithm A3.8 from the NURBS book, pg115
%
% demo
% k = [0 0 0 1 1 1];
% c = [0 1/2 1];
% [coef(2,:,:), coef(1,:,:)] = meshgrid (c, c);
% srf = NURBSmak (coef, {k, k});
% skl = surfderiveval (srf.number(1)-1, ...
%                      srf.order(1)-1, ...
%                      srf.knots{1}, ...
%                      srf.number(2)-1, ...
%                      srf.order(2)-1, ...
%                      srf.knots{2},...
%                      squeeze(srf.coefs(1,:,:)), .5, .5, 1) ;
% assert (skl, [.5 0; 1 0])
%
% demo
% srf = NURBSkntins (srf, {[], rand(1,2)});
% skl = surfderiveval (srf.number(1)-1,...
%                      srf.order(1)-1, ...
%                      srf.knots{1},...
%                      srf.number(2)-1,...
%                      srf.order(2)-1, ...
%                      srf.knots{2},...
%                      squeeze(srf.coefs(1,:,:)), .5, .5, 1) ;
% assert (skl, [.5 0; 1 0], 100*eps)
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
skl = zeros (d+1, d+1);
du = min (d, p);
dv = min (d, q);
uspan = findspan (p, u, U);
for ip=0:p
    Nu(1:ip+1,ip+1) = basisfun (uspan, ip, u, U)';
end
vspan = findspan (q, v, V);
for ip=0:q
    Nv(1:ip+1,ip+1) = basisfun (vspan, ip, v, V)';
end
pkl = surfderivcpts (n, p, U, m, q, V, P, d, uspan-p, uspan, vspan-q, vspan);
for k = 0:du
    dd = min (d-k, dv);
    for l = 0:dd
        skl(k+1,l+1) =0;
        for i=0:q-l
            tmp = 0;
            for j = 0:p-k
                tmp = tmp + Nu(j+1,p-k+1) * pkl(k+1,l+1,j+1,i+1);
            end
            skl(k+1,l+1) = skl(k+1,l+1) + Nv(i+1,q-l+1)*tmp;
        end
    end
end
end