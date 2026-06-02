p = 2;
u = [1.5 2.5 3.5 4.5];
knot_U = [0 0 0 1 2 3 4 4 5 5 5];
Id_knspan = findspan(p, u, knot_U);
B = basisfun(Id_knspan, p, u, knot_U);
der_basisfun = basisfunDerN(Id_knspan, u, p, knot_U, 3);
ConPoint = [0   1   2   3   4   5 6 7
    0 0.2 0.6 0.9 1.3 0.4 1 2];
Curve = BsplineCurve(p, ConPoint, knot_U, u);


p = 3;
u = 0:0.01:1;
knot_U = [0 0 0 0 1/4 1/2 3/4 1 1 1 1];
ConPoint = [0 1 1 2  2.5 1.6    1
    0 0 1 1 -0.1  -1 -0.4];
Curve = BsplineCurve(p, ConPoint, knot_U, u);
plot(ConPoint(1,:),ConPoint(2,:))
hold on
plot(Curve(1,:),Curve(2,:))

p = 3;
u = 0:0.01:1;
knot_U = [0 0 0 0 1 1 1 1];
ConPoint = [0 1 2.0 3.0
    0 1.8 2.0 0];
Curve = BsplineCurve(p, ConPoint, knot_U, u);
plot(ConPoint(1,:),ConPoint(2,:))
hold on
plot(Curve(1,:),Curve(2,:))

p = 3;
u = 0:0.001:1;
knot_U = [0 0 0 0 1/5 3/5 3/5 1 1 1 1];
ConPoint = [0 0.3 2.6 3.2   4 5.5   6
    0 2.1 2.4 2.0   0   0 1.2];
NumDer = 1;
CurveDerK1 = BsplineCurveDerK1(p, knot_U, ConPoint, u, NumDer);
CurveDerK2 = BsplineCurveDerK2(p, knot_U, ConPoint, u, NumDer);



p = 2;
q = 2;
knot_U = [0 0 0 2/5 3/5 1 1 1];
knot_V = [0 0 0 1/5 1/2 4/5 1 1 1];
u = [0.2 0.3];
v = [0.6 0.7];
ConPoint = cell((numel(knot_U) - (p+1)),(numel(knot_V)-(q+1)));
for i = 1:5
    for j = 1:6
        ConPoint{i,j} = [i,j,0]';
    end
end
ConPoint1 = zeros(3,30);
for i = 1:30
    ConPoint1(:,i) = ConPoint{i};
end

p = 2;
q = 2;
knot_U = [0 0 0 0.5 0.5 1 1 1];
knot_V = [0 0 0 1 1 1];
u = 0:0.1:1;
v = 0:0.1:1;
ConPoint = [-1 -1 -1  0  1 -0.6 -0.55 -0.5 0 1 0 0 0 0.5 1;
    1  0 -1 -1 -1 1 0 -0.5 -0.55 -0.6 1 0.5 0 0 0];
Surface = BsplineSurface(p, q, knot_U, knot_V, u, v, ConPoint);


p = 2;
q = 2;
knot_U = [0 0 0 0.5 0.5 1 1 1];
knot_V = [0 0 0 1 1 1];
u = [0.1];
v = [0.4];
ConPoint = [-1 -1 -1  0  1 -0.6 -0.55 -0.5 0 1 0 0 0 0.5 1;
    1  0 -1 -1 -1 1 0 -0.5 -0.55 -0.6 1 0.5 0 0 0];
NumDer = 1;
Surface = BsplineSurface(p, q, knot_U, knot_V, u, v, ConPoint);
SurfaceDerK1 = BsplineSurfaceDerK2(p, q, knot_U, knot_V, u, v, ConPoint, NumDer);
SurfaceDerK2 = BsplineSurfaceDerK1(p, q, knot_U, knot_V, u, v, ConPoint, NumDer);
n = numel(knot_U)-(p+1)-1;
m = numel(knot_V)-(q+1)-1;
skl = surfderiveval (n, p, knot_U, m, q, knot_V, ConPoint, u, v, NumDer);
pkl = surfderivcpts (n, p, knot_U, m, q, knot_V, ConPoint, NumDer);
[CptDerK, ~, ~] = BsplineSurfaceDerKCpts (p, q, knot_U, knot_V, ConPoint, NumDer);

p = 3;
u = [0.2 0.3 0.4];
knot_U = [0 0 0 0 1/4 1/2 3/4 1 1 1 1];
ConPoint = [0 1 5    3    9 7.8 11
    0 6 7 -4.2 -4.5   3  4];
w = [1 1 1 3 1 1 1];
N = NURBSbasisfun(p, u, w, knot_U);
Curve = NURBSCurve(p, u, w, knot_U, ConPoint);


p = 2;
q = 2;
knot_U = [0 0 0 0.5 0.5 1 1 1];
knot_V = [0 0 0 1 1 1];
u = 0:0.1:1;
v = 0:0.1:1;
ConPoint = [-1 -1 -1  0  1 -0.6 -0.55 -0.5 0 1 0 0 0 0.5 1;
    1  0 -1 -1 -1 1 0 -0.5 -0.55 -0.6 1 0.5 0 0 0];
w = [1 1 2 1 1 1 1 1 1 4 1 1 1 5 1];
Surface = BsplineSurface(p, q, knot_U, knot_V, u, v, ConPoint);
Surface = NURBSSurface(p, q, knot_U, knot_V, u, v, w, ConPoint)



coefs = [0.5 1.5 4.5 3.0 7.5 6.0 8.5;
    3.0 5.5 5.5 1.5 1.5 4.0 4.5;
    0.0 0.0 0.0 0.0 0.0 0.0 0.0;
    1   2   3   1   1   1   2];
knots = [0 0 0 1/4 1/2 3/4 3/4 1 1 1];
NURBS = NURBSmak(coefs,knots);

coefs = zeros(3,5,5);
coefs(:,:,1) = [ 0.0  3.0  5.0  8.0 10.0;
    0.0  0.0  0.0  0.0  0.0;
    2.0  2.0  7.0  7.0  8.0];
coefs(:,:,2) = [ 0.0  3.0  5.0  8.0 10.0;
    3.0  3.0  3.0  3.0  3.0;
    0.0  0.0  5.0  5.0  7.0];
coefs(:,:,3) = [ 0.0  3.0  5.0  8.0 10.0;
    5.0  5.0  5.0  5.0  5.0;
    0.0  0.0  5.0  5.0  7.0];
coefs(:,:,4) = [ 0.0  3.0  5.0  8.0 10.0;
    8.0  8.0  8.0  8.0  8.0;
    5.0  5.0  8.0  8.0 10.0];
coefs(:,:,5) = [ 0.0  3.0  5.0  8.0 10.0;
    10.0 10.0 10.0 10.0 10.0;
    5.0  5.0  8.0  8.0 10.0];
knots{1} = [0 0 0 1/3 2/3 1 1 1];
knots{2} = [0 0 0 1/3 2/3 1 1 1];
NURBS = NURBSmak(coefs,knots);


knots{1} = [0 0 0 1 1 1];
knots{2} = [0 0 0 .5 1 1 1];
knots{3} = [0 0 0 0 1 1 1 1];
cx = [0 0.5 1]; nx = length(cx);
cy = [0 0.25 0.75 1]; ny = length(cy);
cz = [0 1/3 2/3 1]; nz = length(cz);
coefs(1,:,:,:) = repmat(reshape(cx,nx,1,1),[1 ny nz]);
coefs(2,:,:,:) = repmat(reshape(cy,1,ny,1),[nx 1 nz]);
coefs(3,:,:,:) = repmat(reshape(cz,1,1,nz),[nx ny 1]);
coefs(4,:,:,:) = 1;
NURBS = NURBSmak(coefs, knots);
EvalParPo = [0.8147    0.9058    0.1270    0.9134    0.6324
    0.0975    0.2785    0.5469    0.9575    0.9649
    0.1576    0.9706    0.9572    0.4854    0.8003];
points = NURBSEval(NURBS,EvalParPo);


NURBSSurf = NURBStestSurf;
p = NURBSEval(NURBSSurf,{linspace(0.0,1.0,20) linspace(0.0,1.0,20)});
h = surf(squeeze(p(1,:,:)),squeeze(p(2,:,:)),squeeze(p(3,:,:)));
title('Test surface.');


knots{1} = [0 0 0 1 1 1];
knots{2} = [0 0 0 .5 1 1 1];
knots{3} = [0 0 0 0 1 1 1 1];
cx = [0 0.5 1]; nx = length(cx);
cy = [0 0.25 0.75 1]; ny = length(cy);
cz = [0 1/3 2/3 1]; nz = length(cz);
coefs(1,:,:,:) = repmat(reshape(cx,nx,1,1),[1 ny nz]);
coefs(2,:,:,:) = repmat(reshape(cy,1,ny,1),[nx 1 nz]);
coefs(3,:,:,:) = repmat(reshape(cz,1,1,nz),[nx ny 1]);
coefs(4,:,:,:) = 1;
NURBS = NURBSmak(coefs, knots);
x = rand(5,1); y = rand(5,1); z = rand(5,1);
EvalParPo = [x y z]';
EvalParPo
[points w] = NURBSEval(NURBS,EvalParPo);

for r = 1:9
    crv = NURBSCirc(r,[],45*pi/180,315*pi/180);
    NURBSplot(crv,50);
    hold on;
end
hold off;
axis equal;
title('NURBS construction of several 2D arcs.');

crv = NURBSline([0.0 0.0 0.0]',[5.0 4.0 2.0]');
NURBSplot(crv,1);
grid on;
title('3D straight line.');
hold off

srf = NURBStestSurf;
NURBSplot(srf,[20 30])
title('Test surface')
hold off


demo
NURBScrv = NURBStestCrv;
NURBSplot(NURBScrv,100)
title('Test curve')
hold off

demo
coefs = [0.0 7.5 15.0 25.0 35.0 30.0 27.5 30.0;
    0.0 2.5  0.0 -5.0  5.0 15.0 22.5 30.0];
knots = [0.0 0.0 0.0 1/6 1/3 1/2 2/3 5/6 1.0 1.0 1.0];
geom = [NURBSmak(coefs,knots)
    NURBSline([30.0 30.0],[20.0 30.0])
    NURBSline([20.0 30.0],[20.0 20.0])
    NURBSCirc(10.0,[10.0 20.0],1.5*pi,0.0)
    NURBSline([10.0 10.0],[0.0 10.0])
    NURBSline([0.0 10.0],[0.0 0.0])
    NURBSCirc(5.0,[22.5 7.5])];
ng = length(geom);
for i = 1:ng
    NURBSplot(geom(i),500);
    hold on;
end
hold off;
axis equal;
title('2D Geometry formed by a series of NURBS curves');



demo
coefs = [0.0 7.5 15.0 25.0 35.0 30.0 27.5 30.0;
    0.0 2.5  0.0 -5.0  5.0 15.0 22.5 30.0];
knots = [0.0 0.0 0.0 1/6 1/3 1/2 2/3 5/6 1.0 1.0 1.0];

geom = [
    NURBSmak(coefs,knots)
    NURBSline([30.0 30.0],[20.0 30.0])
    NURBSline([20.0 30.0],[20.0 20.0])
    NURBSCirc(10.0,[10.0 20.0],1.5*pi,0.0)
    NURBSline([10.0 10.0],[0.0 10.0])
    NURBSline([0.0 10.0],[0.0 0.0])
    NURBSCirc(5.0,[22.5 7.5])
    ];
ng = length(geom);
for i = 1:ng
    NURBSplot(geom(i),500);
    hold on;
end
hold off;
axis equal;
title('2D Geometry formed by a series of NURBS curves');


% Example 1:
U = [0 0 0 0 1 1 1 1];
x = [0 1/3 2/3 1] ;
y = [0 0 0 0];
w = [1 1 1 1];
nrb = NURBSmak([x;y;y;w], U);
u = linspace(0, 1, 30)';
[B, id] = NURBSBasisFunc(u, nrb);
plot(u,B)
N = NURBSbasisfun(3, u, w, U);
xplot = sum(bsxfun(@(x,y) x.*y, B, x),2);
title('Cubic Bernstein polynomials')
hold off
%
% Example 2:
U = [0 0 0 0 1 1 1 1];
x = [0 1/3 2/3 1] ;
y = [0 0 0 0];
w = rand(1,4);
nrb = NURBSmak ([x;y;y;w], U);
u = linspace(0, 1, 30);
B = NURBSBasisFunc (u, nrb);
N = NURBSbasisfun(3, u, w, U);
xplot = sum(bsxfun(@(x,y) x.*y, B, x),2);
plot(xplot,B)
plot(xplot,N)

% Example 3:
p = 1;   q = 2;   m = 2; n = 3;
nrb = NURBS4surf([0 0], [1 0], [0 1], [1 1]);
nrb = NURBSdegelev(nrb, [p-1, q-1]);
aux1 = linspace(0,1,m); aux2 = linspace(0,1,n);
nrb = NURBSkntins(nrb, {aux1(2:end-1), aux2(2:end-1)});
u = rand (1, 3); v = rand (1, 2);
u = u - min (u); u = u / max (u);
v = v - min (v); v = v / max (v);
[B, N] = NURBSBasisFunc({u, v}, nrb);

% Example 4:
p1 = 2;   p2 = 3;   p3 = 2;
n1 = 4;   n2 = 5;   n3 = 4;
Lx = 1;  Ly = 1;   Lz = 1;
crv = NURBSline([1 0], [2 0]);
nrb = NURBSTransp(NURBSRevolve(crv, [], [0 0 1], pi/2));
nrb = NURBSExtrude(nrb, [0 0 1]);
nrb = NURBSdegelev(nrb, [p1-1, p2-2, p3-1]);
aux1 = linspace(0,1,n1); aux2 = linspace(0,1,n2); aux3 = linspace(0,1,n3);
nrb = NURBSkntins(nrb, {aux1(2:end-1), aux2(2:end-1), aux3(2:end-1)});
u = rand (1, 12); v = rand (1, 10); w = rand (1, 15);
u = u - min (u); u = u / max (u);
v = v - min (v); v = v / max (v);
w = w - min (w); w = w / max (w);
[B, N] = NURBSBasisFunc({u, v, w}, nrb);

demo
U = [0 0 0 0 1 1 1 1];
x = [0 1/3 2/3 1] ;
y = [0 0 0 0];
w = [1 1 1 1];
nrb = NURBSmak ([x;y;y;w], U);
u = linspace(0, 1, 30);
[Bu, id] = NURBSBasisFunDer (u, nrb);
plot(u, Bu)
title('Derivatives of the cubic Bernstein polynomials')
hold off

test
U = [0 0 0 0 1 1 1 1];
x = [0 1/3 2/3 1] ;
y = [0 0 0 0];
w = rand(1,4);
nrb = NURBSmak ([x;y;y;w], U);
u = linspace(0, 1, 30);
[Bu, id] = NURBSBasisFunDer (u, nrb);
plot(u, Bu)
assert (sum(Bu, 2), zeros(numel(u), 1), 1e-10),

test
U = [0 0 0 0 1/2 1 1 1 1];
x = [0 1/4 1/2 3/4 1] ;
y = [0 0 0 0 0];
w = rand(1,5);
nrb = NURBSmak ([x;y;y;w], U);
u = linspace(0, 1, 300);
[Bu, id] = NURBSBasisFunDer (u, nrb);
assert (sum(Bu, 2), zeros(numel(u), 1), 1e-10)

test
p = 2;   q = 3;   m = 4; n = 5;
Lx  = 1; Ly  = 1;
u = linspace(0, 1, 400);
nrb = NURBS4surf([0 0], [1 0], [0 1], [1 1]);
nrb = NURBSdegelev(nrb, [p-1, q-1]);
aux1 = linspace(0,1,m); aux2 = linspace(0,1,n);
nrb = NURBSkntins(nrb, {aux1(2:end-1), aux2(2:end-1)});
nrb.coefs (4,:,:) = nrb.coefs(4,:,:) + rand (size (nrb.coefs (4,:,:)));
[Bu, Bv, N] = NURBSBasisFunDer({rand(1, 3), rand(1, 2)}, nrb);



demo
pnts = [ 0.0  3.0  4.5  6.5 8.0 10.0;
    0.0  0.0  0.0  0.0 0.0  0.0;
    2.0  2.0  7.0  4.0 7.0  9.0];
crv1 = NURBSmak(pnts, [0 0 0 1/3 0.5 2/3 1 1 1]);
pnts= [ 0.0  3.0  5.0  8.0 10.0;
    10.0 10.0 10.0 10.0 10.0;
    3.0  5.0  8.0  6.0 10.0];
crv2 = NURBSmak(pnts, [0 0 0 1/3 2/3 1 1 1]);
pnts= [ 0.0 0.0 0.0 0.0;
    0.0 3.0 8.0 10.0;
    2.0 0.0 5.0 3.0];
crv3 = NURBSmak(pnts, [0 0 0 0.5 1 1 1]);
pnts= [ 10.0 10.0 10.0 10.0 10.0;
    0.0   3.0  5.0  8.0 10.0;
    9.0   7.0  7.0 10.0 10.0];
crv4 = NURBSmak(pnts, [0 0 0 0.25 0.75 1 1 1]);
srf = NURBScoons(crv1, crv2, crv3, crv4);
NURBSplot(srf,[20 20]);
title('Construction of a bilinearly blended Coons surface.');
hold off



demo
crv = NURBStestCrv;
NURBSplot(crv,48);
title('First derivatives along a test curve.');
tt = linspace(0.0,1.0,9);
dcrv = NURBSDeriv(crv);
[p1, dp] = NURBSDeval(crv,dcrv,tt);
p2 = vecnorm(dp);
hold on;
plot(p1(1,:),p1(2,:),'ro');
h = quiver(p1(1,:),p1(2,:),p2(1,:),p2(2,:),0);
set(h,'Color','black');
hold off;

demo
srf = NURBStestSurf;
p = NURBSEval(srf,{linspace(0.0,1.0,20) linspace(0.0,1.0,20)});
h = surf(squeeze(p(1,:,:)),squeeze(p(2,:,:)),squeeze(p(3,:,:)));
set(h,'FaceColor','blue','EdgeColor','blue');
title('First derivatives over a test surface.');
npts = 5;
tt = linspace(0.0,1.0,npts);
dsrf = NURBSDeriv(srf);
[p1, dp] = NURBSDeval(srf, dsrf, {tt, tt});
up2 = vecnorm(dp{1});
vp2 = vecnorm(dp{2});
hold on;
plot3(p1(1,:),p1(2,:),p1(3,:),'ro');
h1 = quiver3(p1(1,:),p1(2,:),p1(3,:),up2(1,:),up2(2,:),up2(3,:));
h2 = quiver3(p1(1,:),p1(2,:),p1(3,:),vp2(1,:),vp2(2,:),vp2(3,:));
set(h1,'Color','black');
set(h2,'Color','black');

hold off;

test
knots{1} = [0 0 0 1 1 1];
knots{2} = [0 0 0 .5 1 1 1];
knots{3} = [0 0 0 0 1 1 1 1];
cx = [0 0.5 1]; nx = length(cx);
cy = [0 0.25 0.75 1]; ny = length(cy);
cz = [0 1/3 2/3 1]; nz = length(cz);
coefs(1,:,:,:) = repmat(reshape(cx,nx,1,1),[1 ny nz]);
coefs(2,:,:,:) = repmat(reshape(cy,1,ny,1),[nx 1 nz]);
coefs(3,:,:,:) = repmat(reshape(cz,1,1,nz),[nx ny 1]);
coefs(4,:,:,:) = 1;
nurbs = NURBSmak(coefs, knots);
x = rand(5,1); y = rand(5,1); z = rand(5,1);
tt = [x y z]';
ders = NURBSDeriv(nurbs);
[points,jac] = NURBSDeval(nurbs,ders,tt);
assert(points,tt,1e-10)
assert(jac{1}(1,:,:),ones(size(jac{1}(1,:,:))),1e-12)
assert(jac{2}(2,:,:),ones(size(jac{2}(2,:,:))),1e-12)
assert(jac{3}(3,:,:),ones(size(jac{3}(3,:,:))),1e-12)

test
knots{1} = [0 0 0 1 1 1];
knots{2} = [0 0 0 0 1 1 1 1];
knots{3} = [0 0 0 1 1 1];
cx = [0 0 1]; nx = length(cx);
cy = [0 0 0 1]; ny = length(cy);
cz = [0 0.5 1]; nz = length(cz);
coefs(1,:,:,:) = repmat(reshape(cx,nx,1,1),[1 ny nz]);
coefs(2,:,:,:) = repmat(reshape(cy,1,ny,1),[nx 1 nz]);
coefs(3,:,:,:) = repmat(reshape(cz,1,1,nz),[nx ny 1]);
coefs(4,:,:,:) = 1;
coefs = coefs([2 1 3 4],:,:,:);
nurbs = NURBSmak(coefs, knots);
x = rand(5,1); y = rand(5,1); z = rand(5,1);
tt = [x y z]';
dnurbs = NURBSDeriv(nurbs);
[points, jac] = NURBSDeval(nurbs,dnurbs,tt);
assert(points,[y.^3 x.^2 z]',1e-10);
assert(jac{2}(1,:,:),3*y'.^2,1e-12)
assert(jac{1}(2,:,:),2*x',1e-12)
assert(jac{3}(3,:,:),ones(size(z')),1e-12)


demo
srf = NURBScylind(3,1,[],3*pi/2,pi);
NURBSplot(srf,[20,20]);
axis equal;
title('Cylinderical section by extrusion of a circular arc.');
hold off


test
line = NURBSmak([0.0 1.5; 0.0 3.0],[0.0 0.0 1.0 1.0]);
pk   = curvederivcpts (line.number-1, line.order-1, line.knots,line.coefs(1,:), 2);
assert (pk, [0 3/2; 3/2 0], 100*eps);

test
k = [0 0 0 1 1 1];
coefs(:,1) = [0;0;0;1];
coefs(:,2) = [1;0;1;1];
coefs(:,3) = [1;1;1;1];
crv = NURBSmak (coefs, k);
ck = curvederiveval (crv.number-1, crv.order-1, crv.knots, squeeze (crv.coefs(1,:,:)), 0.5, 2);
assert(ck, [0.75; 1; -2]);
ck = curvederiveval (crv.number-1, crv.order-1, crv.knots, squeeze (crv.coefs(2,:,:)), 0.5, 2);
assert(ck, [0.25; 1; 2]);
ck = curvederiveval (crv.number-1, crv.order-1, crv.knots, squeeze (crv.coefs(3,:,:)), 0.5, 2);
assert(ck, [0.75; 1; -2]);



test %% 1D
nrb =   NURBSkntins (NURBSCirc (1, [0 0], 0, pi/2), .5);
u = 0:.1:.9;
index = 1:nrb.number;
e = zeros (numel (u), numel (index), 1);
for jj = 1:numel (index)
    deltap = .1 * rand (3, 1);
    nrb2 = NURBSmodp (nrb, deltap, index(jj));
    der_ex = NURBSeval_der_p (nrb, index(jj), u);
    p2 = NURBSEval (nrb2, u);
    p1 = NURBSEval (nrb, u);
    der_fd = (p2 - p1) ./ deltap;
    e(:,jj) = sqrt (sum ((repmat (der_ex, 3, 1) - der_fd).^2, 1));
end
assert (max(e(:)) < 1.e-8);

test %% 2D
crv = NURBSline([1 0], [2 0]);
nrb = NURBSTransp (NURBSRevolve (crv, [], [0 0 1], pi/2));
new_knots = linspace (1/9, 8/9, 8);
nrb = NURBSkntins (nrb, {new_knots, new_knots});
u = 0:.1:.9;
v = u;
e = zeros (nrb.number(1) * nrb.number(2), numel (u), numel (v));
for index = 1:nrb.number(1) * nrb.number(2)
    deltap = .1 * rand (3, 1);
    nrb2 = NURBSmodp (nrb, deltap, index);
    der_ex = NURBSeval_der_p (nrb, index, {u v});
    p2 = NURBSEval (nrb2, {u v});
    p1 = NURBSEval (nrb, {u v});
    der_fd = (p2 - p1) ./ deltap;
    der_ex = reshape (repmat (der_ex, 3, 1), size(der_fd));
    e(index,:,:) = sqrt (sum ((der_ex - der_fd).^2, 1));
end
assert (max(e(:)) < 1.e-8)

test %% 3D
crv = NURBSline([1 0], [2 0]);
nrb = NURBSTransp (NURBSRevolve (crv, [], [0 0 1], pi/2));
nrb = NURBSExtrude (nrb, [0 0 1]);
u = 0:.1:.9;
v = u;
w = u;
e = zeros (nrb.number(1) * nrb.number(2) * nrb.number(3), numel(u), numel(v), numel(w));
for index = 1:nrb.number(1) * nrb.number(2) * nrb.number(3)
    deltap = .1 * rand (3, 1);
    nrb2 = NURBSmodp (nrb, deltap, index);
    der_ex = NURBSeval_der_p (nrb, index, {u v w});
    p2 = NURBSEval (nrb2, {u v w});
    p1 = NURBSEval (nrb, {u v w});
    der_fd = (p2 - p1) ./ deltap;
    der_ex = reshape (repmat (der_ex, 3, 1), size (der_fd));
    e(index,:,:,:) = sqrt (sum ((der_ex - der_fd).^2, 1));
end
assert (max (e(:)) < 1.e-8);



test % 1D
nrb = NURBSkntins (NURBSCirc (1, [0 0], 0, pi/2), .5);
u = linspace (0, 1, 11);
delta_w = .01;
n = nrb.number;
der_ex = zeros (3, numel (u), n);
der_fd = zeros (3, numel (u), n);
for iw = 1:n
    new_w1   = nrb.coefs (4, iw) + delta_w;
    new_w2   = nrb.coefs (4, iw) - delta_w;
    nrb1 = NURBSmodw (nrb, new_w1, iw);
    nrb2 = NURBSmodw (nrb, new_w2, iw);
    der_ex(:,:,iw) = NURBSeval_der_w (nrb, iw, u);
    p2 = NURBSEval (nrb2, u);
    p1 = NURBSEval (nrb1, u);
    der_fd(:,:,iw) = -(p2 - p1) ./ (2*delta_w);
end
error = max (abs (der_ex(:) - der_fd(:)));
assert (error < 1.e-4)

test %2D
crv = NURBSline([1 0], [2 0]);
nrb = NURBSTransp (NURBSRevolve (crv, [], [0 0 1], pi/2));
new_knots = linspace (1/9, 8/9, 8);
nrb = NURBSkntins (nrb, {new_knots, new_knots});
u = linspace (0, 1, 5);
v = u;
delta_w = .01;
n = nrb.number(1) * nrb.number(2);
der_ex = zeros (3, numel(u)* numel(v), n);
der_fd = zeros (3, numel(u)* numel(v), n);
for iw = 1:nrb.number
    new_w1   = nrb.coefs (4, iw) + delta_w;
    new_w2   = nrb.coefs (4, iw) - delta_w;
    nrb1 = NURBSmodw (nrb, new_w1, iw);
    nrb2 = NURBSmodw (nrb, new_w2, iw);
    der_ex(:,:,iw) = NURBSeval_der_w (nrb, iw, {u v});
    p2 = NURBSEval (nrb2, {u v});
    p1 = NURBSEval (nrb1, {u v});
    der_fd(:,:,iw) = reshape (-(p2 - p1) ./ (2*delta_w), 3, []);
end
error = max (abs (der_ex(:) - der_fd(:)));
assert (error < 1.e-5)

test % 3D
crv = NURBSline([1 0], [2 0]);
nrb = NURBSTransp (NURBSRevolve (crv, [], [0 0 1], pi/2));
nrb = NURBSExtrude (nrb, [0 0 1]);
u = 0:.33:.99;
v = 0:.1:.9;
w = [.25 .5 .75];
delta_w = .01;
n = nrb.number(1) * nrb.number(2) * nrb.number(3);
der_ex = zeros (3, numel(u)*numel(v)*numel(w), n);
der_fd = zeros (3, numel(u)*numel(v)*numel(w), n);
for iw = 1:nrb.number
    new_w1   = nrb.coefs (4, iw) + delta_w;
    new_w2   = nrb.coefs (4, iw) - delta_w;
    nrb1 = NURBSmodw (nrb, new_w1, iw);
    nrb2 = NURBSmodw (nrb, new_w2, iw);
    der_ex(:,:,iw) = NURBSeval_der_w (nrb, iw, {u v w});
    p2 = NURBSEval (nrb2, {u v w});
    p1 = NURBSEval (nrb1, {u v w});
    der_fd(:,:,iw) = reshape (-(p2 - p1) ./ (2*delta_w), 3, []);
end
error = max (max (squeeze (max (abs (der_ex - der_fd)))));
assert (error < 1.e-4)



test
nrb = NURBS4surf ([0 0], [1 0], [2 3], [5 4]);
p = NURBSEval (nrb, {.25 .75});
u = NURBSinverse (nrb, p, 'Display', false);
assert (norm (u - [.25; .75]) < 1e-8);

test
nrb = NURBS4surf ([0 0], [1 0], [2 3], [5 4]);
nrb = NURBSdegelev (NURBSExtrude (nrb, [0 2 1]), [3 3 3]);
p = NURBSEval (nrb, {.25 .75 .05});
u = NURBSinverse (nrb, p, 'Display', false, 'TolX', 1e-12, 'TolFun', 1e-10);
assert (norm (u - [.25; .75; .05]) < 1e-8);

%!shared nrbs
% demo

% demo
srf = NURBSsquare ([], 1, 2, 2, 4);
assert (srf.order, [3 3]);
knt = [0 0 0 1/4 1/2 3/4 1 1 1];
assert (srf.knots, {knt knt})
x = linspace (0, 1, 100);
[X,Y] = ndgrid (x, x);
vals = NURBSEval (srf, {x x});
assert (squeeze(vals(1,:,:)), X, 1e-15);
assert (squeeze(vals(2,:,:)), 2*Y, 1e-15);



% demo
c = NURBSCirc (1, [0 0], 0,  pi/3);
l = NURBSmeasure(c, 0, 1, 1e-7);
assert (l, pi/3, 1e-7)

% demo
c = NURBSCirc (1, [0 0], 0,  pi/2);
s = zeros (1, 100); e = linspace (0, 1, 100);
for ii = 1:100
    l(ii) = NURBSmeasure (c, s(ii), e(ii), 1e-7);
end
xx = NURBSEval (c, e);
theta = atan2 (xx(2,:), xx(1,:));
assert (l, theta, 1e-7)

% demo
c = NURBSCirc (1, [0 0], 0,  pi/2);
s = 0; e = linspace (0, 1, 100);
for ii = 1:100
    l(ii) = NURBSmeasure (c, s, e(ii), 1e-7);
end
l2 = NURBSmeasure (c, s, e, 1e-7);
assert (l, l2, eps)




%!demo
vol = NURBSRevolve(NURBS4surf([1 0], [2 0], [1 1], [2 1]), [0 0 0], [0 1 0], pi/8);
NURBSplot(vol,[5 10 20]);
title('NURBS volume and the same after reordering the directions')
hold on
vol.coefs(1,:,:) = vol.coefs(1,:,:) + 2;
vol = NURBSpermute(vol,[2 3 1]);
NURBSplot(vol,[5 10 20]);
hold off

% demo
vol = NURBSRevolve (NURBS4surf ([1 0], [2 0], [1 1], [2 1]), [0 0 0], [0 1 0], pi/8);
perm1 = [1 3 2];
perm2 = [2 1 3];
vol2 = NURBSpermute (vol, perm1);
vol3 = NURBSpermute (vol, perm2);
assert (vol.number(perm1), vol2.number)
assert (vol.order(perm1), vol2.order)
assert ({vol.knots{perm1}}, vol2.knots)
assert (permute(vol.coefs, [1, perm1+1]), vol2.coefs)
assert (vol.number(perm2), vol3.number)
assert (vol.order(perm2), vol3.order)
assert ({vol.knots{perm2}}, vol3.knots)
assert (permute(vol.coefs, [1, perm2+1]), vol3.coefs)





% demo
k = [0 0 1 1];
c = [0 1];
coef = zeros(3,2,2);
[coef(2,:,:), coef(1,:,:)] = meshgrid (c, c);
coef(3,:,:) = coef(1,:,:);
srf = NURBSmak (coef, {k, k});
[u, v] = meshgrid (linspace(0,1,11));
uv = [u(:)';v(:)'];
skl = NURBSsurfderiveval (srf, uv, 0);
aux = NURBSEval(srf,uv);
assert (squeeze (skl (1:2,1,1,:)), aux(1:2,:), 1e3*eps)


% demo
k = [0 0 1 1];
c = [0 1];
coef = zeros(3,2,2);
[coef(2,:,:), coef(1,:,:)] = meshgrid (c, c);
coef(3,:,:) = coef(1,:,:);
srf = NURBSmak (coef, {k, k});
srf = NURBSkntins (srf, {[], rand(2,1)});
[u, v] = meshgrid (linspace(0,1,11));
uv = [u(:)';v(:)'];
skl = NURBSsurfderiveval (srf, uv, 0);
aux = NURBSEval(srf,uv);
assert (squeeze (skl (1:2,1,1,:)), aux(1:2,:), 1e3*eps)

%!shared srf, uv
% demo
k = [0 0 0 1 1 1];
c = [0 1/2 1];
coef = zeros(3,3,3);
[coef(1,:,:), coef(2,:,:)] = meshgrid (c, c);
coef(3,:,:) = coef(1,:,:);
srf = NURBSmak (coef, {k, k});
ders= NURBSDeriv (srf);
[u, v] = meshgrid (linspace(0,1,11));
uv = [u(:)';v(:)'];
skl = NURBSsurfderiveval (srf, uv, 1);
[fun, der] = NURBSDeval (srf, ders, uv);
assert (squeeze (skl (1:2,1,1,:)), fun(1:2,:), 1e3*eps)
assert (squeeze (skl (1:2,2,1,:)), der{1}(1:2,:), 1e3*eps)
assert (squeeze (skl (1:2,1,2,:)), der{2}(1:2,:), 1e3*eps)
%!
% demo
srf = NURBSdegelev (srf, [3, 1]);
ders= NURBSDeriv (srf);
[fun, der] = NURBSDeval (srf, ders, uv);
skl = NURBSsurfderiveval (srf, uv, 1);
assert (squeeze (skl (1:2,1,1,:)), fun(1:2,:), 1e3*eps)
assert (squeeze (skl (1:2,2,1,:)), der{1}(1:2,:), 1e3*eps)
assert (squeeze (skl (1:2,1,2,:)), der{2}(1:2,:), 1e3*eps)

%!shared uv
% demo
k = [0 0 0 1 1 1];
c = [0 1/2 1];
[coef(2,:,:), coef(1,:,:)] = meshgrid (c, c);
coef(3,:,:) = coef(1,:,:);
srf = NURBSmak (coef, {k, k});
ders= NURBSDeriv (srf);
[u, v] = meshgrid (linspace(0,1,11));
uv = [u(:)';v(:)'];
skl = NURBSsurfderiveval (srf, uv, 1);
[fun, der] = NURBSDeval (srf, ders, uv);
assert (squeeze (skl (1:2,1,1,:)), fun(1:2,:), 1e3*eps)
assert (squeeze (skl (1:2,2,1,:)), der{1}(1:2,:), 1e3*eps)
assert (squeeze (skl (1:2,1,2,:)), der{2}(1:2,:), 1e3*eps)
%!
% demo
p = 3;  q = 3;
mcp = 5; ncp = 5;
Lx  = 10*rand(1); Ly  = Lx;
srf = nrbdegelev (nrb4surf ([0 0], [Lx, 0], [0 Ly], [Lx Ly]), [p-1, q-1]);
%%srf = NURBSkntins (srf, {linspace(0,1,mcp-p+2)(2:end-1), linspace(0,1,ncp-q+2)(2:end-1)});
%%srf.coefs = permute (srf.coefs, [1 3 2]);
ders= NURBSDeriv (srf);
[fun, der] = NURBSDeval (srf, ders, uv);
skl = NURBSsurfderiveval (srf, uv, 1);
assert (squeeze (skl (1:2,1,1,:)), fun(1:2,:), 1e3*eps)
assert (squeeze (skl (1:2,2,1,:)), der{1}(1:2,:), 1e3*eps)
assert (squeeze (skl (1:2,1,2,:)), der{2}(1:2,:), 1e3*eps)

%!shared srf, uv, P, dPdx, d2Pdx2, c1, c2
% demo
[u, v] = meshgrid (linspace(0,1,10));
uv = [u(:)';v(:)'];
c1 = NURBSmak([0 1/2 1; 0 1 0],[0 0 0 1 1 1]);
c1 = nrbtform (c1, vecrotx (pi/2));
c2  = nrbtform(c1, vectrans([0 1 0]));
srf = nrbdegelev (nrbruled (c1, c2), [3, 1]);
skl = NURBSsurfderiveval (srf, uv, 2);
P = squeeze(skl(:,1,1,:));
dPdx = squeeze(skl(:,2,1,:));
d2Pdx2 = squeeze(skl(:,3,1,:));
%!assert(P(3,:), 2*(P(1,:)-P(1,:).^2),100*eps)
%!assert(dPdx(3,:), 2-4*P(1,:), 100*eps)
%!assert(d2Pdx2(3,:), -4+0*P(1,:), 100*eps)
srf = nrbdegelev (nrbruled (c1, c2), [5, 6]);
skl = NURBSsurfderiveval (srf, uv, 2);
P = squeeze(skl(:,1,1,:));
dPdx = squeeze(skl(:,2,1,:));
d2Pdx2 = squeeze(skl(:,3,1,:));
aux = NURBSEval(srf,uv);
assert (squeeze (skl (1:2,1,1,:)), aux(1:2,:), 1e3*eps)
skl = NURBSsurfderiveval (srf, uv, 0);
aux = NURBSEval (srf, uv);
assert (squeeze (skl (1:2,1,1,:)), aux(1:2,:), 1e3*eps)
[u, v] = meshgrid (linspace(0,1,10));
uv = [u(:)';v(:)'];
c1 = NURBSmak([0 1/2 1; 0.1 1.6 1.1; 0 0 0],[0 0 0 1 1 1]);
c2 = NURBSmak([0 1/2 1; 0.1 1.6 1.1; 1 1 1],[0 0 0 1 1 1]);
srf = NURBSdegelev (nrbruled (c1, c2), [0, 1]);
skl = NURBSsurfderiveval (srf, uv, 2);
P = squeeze(skl(:,1,1,:));
dPdu = squeeze(skl(:,2,1,:));
dPdv = squeeze(skl(:,1,2,:));
d2Pdu2 = squeeze(skl(:,3,1,:));
aux = NURBSEval(srf,uv);
assert (squeeze (skl (1:2,1,1,:)), aux(1:2,:), 1e3*eps)
skl = NURBSsurfderiveval (srf, uv, 0);
aux = NURBSEval(srf,uv);
assert (squeeze (skl (1:2,1,1,:)), aux(1:2,:), 1e3*eps)

% demo
srf = NURBS4surf([0 0], [1 0], [0 1], [1 1]);
geo = NURBSdegelev (srf, [3 3]);
geo = NURBSkntins (geo, {[.1:.1:.9], [.2:.2:.8]});
[u, v] = meshgrid (linspace(0,1,10));
uv = [u(:)';v(:)'];
skl = NURBSsurfderiveval (geo, uv, 2);
dgeo = NURBSDeriv (geo);
[pnts, ders] = NURBSDeval (geo, dgeo, uv);
assert (ders{1}, squeeze(skl(:,2,1,:)), 1e-9)
assert (ders{2}, squeeze(skl(:,1,2,:)), 1e-9)



% demo
breaks = [0 1 2 3 4];
degree = 3;
knots = kntbrkdegmult (breaks, degree);
assert (knots, [0 0 0 0 1 2 3 4 4 4 4])

% demo
breaks = [0 1 2 3 4];
degree = 3;
reg    = 1;
knots = kntbrkdegmult (breaks, degree, reg);
assert (knots, [0 0 0 0 1 1 2 2 3 3 4 4 4 4])

% demo
breaks = [0 1 2 3 4];
degree = 3;
reg    = [0 1 2];
knots = kntbrkdegmult (breaks, degree, reg);
assert (knots, [0 0 0 0 1 1 1 2 2 3 4 4 4 4])

% demo
breaks = {[0 1 2 3 4] [0 1 2 3]};
degree = [3 2];
reg    = {[0 1 2] 0};
knots = kntbrkdegmult (breaks, degree, reg);
assert (knots, {[0 0 0 0 1 1 1 2 2 3 4 4 4 4] [0 0 0 1 1 2 2 3 3 3]})



% demo
breaks = [0 1 2 3 4];
degree = 3;
knots = kntbrkdegmult (breaks, degree);
assert (knots, [0 0 0 0 1 2 3 4 4 4 4])

% demo
breaks = [0 1 2 3 4];
degree = 3;
mult   = 2;
knots = kntbrkdegmult (breaks, degree, mult);
assert (knots, [0 0 0 0 1 1 2 2 3 3 4 4 4 4])

% demo
breaks = [0 1 2 3 4];
degree = 3;
mult   = [1 2 3];
knots = kntbrkdegmult (breaks, degree, mult);
assert (knots, [0 0 0 0 1 2 2 3 3 3 4 4 4 4])

% demo
breaks = {[0 1 2 3 4] [0 1 2 3]};
degree = [3 2];
mult   = {[1 2 3] 2};
knots = kntbrkdegmult (breaks, degree, mult);
assert (knots, {[0 0 0 0 1 2 2 3 3 3 4 4 4 4] [0 0 0 1 1 2 2 3 3 3]})




% demo
crv  = NURBSdegelev (NURBSline(), 3);
acrv = NURBSkntins (crv, [.11 .11 .11]);
[rcrv, t] = crvkntremove (acrv, .11, 8, 3, 3, 1e-10);
assert (crv.knots, rcrv.knots, 1e-10);
assert (t, 3);

% demo
crv  = NURBSCirc ();
acrv = NURBSkntins (crv, [.3 .3]);
[rcrv, t] = crvkntremove (acrv, .3, 7, 2, 2, 1e-10);
assert (crv.knots, rcrv.knots, 1e-10);
assert (t, 2);




% demo
U = {[0 0 1/2 1 1], [0 0 0 1 1]};
p = [3, 3];
[X, Y] = meshgrid (linspace(0, 1, 30));
u = [X(:), Y(:)]';
N = Tbasisfun (u, p, U);
surf (X, Y, reshape (N, size(X)))
title('Basis function associated to a local knot vector')
hold off

% demo
U = [0 1/2 1];
p = 1;
u = [0.3 0.4 0.6 0.7];
[N, Nder] = Tbasisfun (u, p, U);
assert (N, [0.6 0.8 0.8 0.6], 1e-12);
assert (Nder, [2 2 -2 -2], 1e-12);

% demo
U = {[0 1/2 1] [0 1/2 1]};
p = [1 1];
u = [0.3 0.4 0.6 0.7; 0.3 0.4 0.6 0.7];
[N, Nder] = Tbasisfun (u, p, U);
assert (N, [0.36 0.64 0.64 0.36], 1e-12);
assert (Nder, [1.2 1.6 -1.6 -1.2; 1.2 1.6 -1.6 -1.2], 1e-12);

% demo
U = {[0 1/2 1] [0 1/2 1] [0 1/2 1]};
p = [1 1 1];
u = [0.4 0.4 0.6 0.6; 0.4 0.4 0.6 0.6; 0.4 0.6 0.4 0.6];
[N, Nder] = Tbasisfun (u, p, U);
assert (N, [0.512 0.512 0.512 0.512], 1e-12);
assert (Nder, [1.28 1.28 -1.28 -1.28; 1.28 1.28 -1.28 -1.28; 1.28 -1.28 1.28 -1.28], 1e-12);



