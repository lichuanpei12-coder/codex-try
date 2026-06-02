%% constructing the line
clear
clc
knots{1} = [0 0 0 1 1 2 2 3 3 4 4 4]; % 12
knots{2} = [0 0 1 1]; % 4
knots{3} = [0 0 0 1 1 2 2 2]; % 8
dim = 3;
Num_x = 9; Num_y = 2; Num_z = 5;
coefs = zeros(dim+1,Num_x,Num_y,Num_z);
w = 1/sqrt(2);
coefs(:,1,1,:) = [1   1 1  1  3
                  0   0 0  0  0
                  4 2.5 1 -1 -1
                  1   1 1  w  1];
coefs(:,1,2,:) = [2   2 2 2 3
                  0   0 0 0 0
                  4 2.5 1 0 0
                  1   1 1 w 1];
coefs(:,2,1,:) = [1   1 1   1  3
                  1   1 1   1  1
                  4 2.5 1  -1 -1
                  w   w w 0.5  w];
coefs(:,2,2,:) = [2   2 2   2 3
                  2   2 2   2 2
                  4 2.5 1   0 0
                  w   w w 0.5 w];
coefs(:,3,1,:) = [0   0 0  0  3
                  1   1 1  1  1
                  4 2.5 1 -2 -2
                  1   1 1  w  1];
coefs(:,3,2,:) = [0   0 0  0  3
                  2   2 2  2  2
                  4 2.5 1 -2 -2
                  1   1 1  w  1];
coefs(:,4,1,:) = [-1 -1 -1  -1  3
                   1  1  1   1  1
                  4 2.5  1  -3 -3
                  w   w  w 0.5  w];
coefs(:,4,2,:) = [-2 -2 -2  -2  3
                   2  2  2   2  2
                  4 2.5  1  -4 -4
                  w   w  w 0.5  w];
coefs(:,5,1,:) = [-1 -1 -1 -1  3
                  0   0  0  0  0
                  4 2.5  1 -3 -3
                  1   1  1  w  1];
coefs(:,5,2,:) = [-2 -2 -2 -2  3
                  0   0  0  0  0
                  4 2.5  1 -4 -4
                  1   1  1  w  1];
coefs(:,6,1,:) = [-1  -1 -1  -1  3
                  -1  -1 -1  -1 -1
                   4 2.5  1  -3 -3
                   w   w  w 0.5  w];
coefs(:,6,2,:) = [-2  -2 -2  -2  3
                  -2  -2 -2  -2 -2
                   4 2.5  1  -4 -4
                   w   w  w 0.5  w];
coefs(:,7,1,:) = [0   0  0  0  3
                 -1  -1 -1 -1 -1
                  4 2.5  1 -2 -2
                  1   1  1  w  1];
coefs(:,7,2,:) = [ 0   0  0  0  3
                  -2  -2 -2 -2 -2
                   4 2.5  1 -2 -2
                   1   1  1  w  1];
coefs(:,8,1,:) = [ 1   1  1   1  3
                  -1  -1 -1  -1 -1
                   4 2.5  1  -1 -1
                   w   w  w 0.5  w];
coefs(:,8,2,:) = [ 2   2  2   2  3
                  -2  -2 -2  -2 -2
                   4 2.5  1   0  0
                   w   w  w 0.5  w];
coefs(:,9,1,:) = [1   1 1  1  3
                  0   0 0  0  0
                  4 2.5 1 -1 -1
                  1   1 1  w  1];
coefs(:,9,2,:) = [2   2 2 2 3
                  0   0 0 0 0
                  4 2.5 1 0 0
                  1   1 1 w 1];
coefs(1,:,:,:) = coefs(1,:,:,:).*coefs(4,:,:,:);
coefs(2,:,:,:) = coefs(2,:,:,:).*coefs(4,:,:,:);
coefs(3,:,:,:) = coefs(3,:,:,:).*coefs(4,:,:,:);
NURBS = NURBSmak(coefs,knots);
NURBSplot(NURBS, [40 40 40], 'light', 'on')
figure
NURBSKntplot(NURBS)
figure
NURBSCtrlplot(NURBS)
%
iknots{1} = [0.5 1.5 2.5 3.5]; % 12
iknots{2} = [0.5]; % 4
iknots{3} = [0.5 1.5]; % 8
inurbs = NURBSkntins(NURBS,iknots)
figure
NURBSKntplot(inurbs)
figure
NURBSCtrlplot(inurbs)
%
curve1 = NURBSCirc(1);
curve2 = NURBSCirc(2);
surf = NURBSRuled(curve1,curve2);
NURBSplot(surf, [400 400], 'light', 'on')
vol = NURBSRevolve(surf,[4 0 0],[4,4,0],pi/2);
NURBSplot(vol, [100 100 100], 'light', 'on')
NURBSCtrlplot(vol)
%
vol = NURBSExtrude(surf,[0 0 4]);
NURBSplot(vol, [100 100 100], 'light', 'on')
NURBSCtrlplot(vol)
% line and surface
clear
clc
coefs = zeros(2,2,2);
coefs(:,:,1) = [0 0; 0 1];
coefs(:,:,2) = [1 1; 0 1];
knots{1} = [0 0 1 1];
knots{2} = [0 0 1 1];
NURBS = NURBSmak(coefs,knots);
NURBSplot(NURBS, [100 100], 'light', 'on')
NURBSCtrlplot(NURBS)
iknots{1} = [0.1 0.3];
iknots{2} = [0.1 0.3];
inurbs = NURBSkntins(NURBS,iknots);
figure
NURBSKntplot(inurbs)
figure
NURBSCtrlplot(inurbs)
coefs = [0 0; 0 1];
knots = [0 0 1 1];
NURBS = NURBSmak(coefs,knots);
NURBSplot(NURBS, 100, 'light', 'on')
inurbs = NURBSdegelev(NURBS,1)
NURBSplot(inurbs, 100, 'light', 'on')
u = linspace(0, 1, 3000);
[B, id] = NURBSBasisFunc (u, inurbs);
id1 = zeros(size(u,inurbs.number));
B1 = zeros(size(u,inurbs.number));
u = linspace(0, 5, 3000);
xplot1 = cell(inurbs.number,1);
for i = 1:inurbs.number
    for j = 1:size(id,2)
        id1(find(id(:,j) == i),i) = i;
        B1(find(id(:,j) == i),i) = B(find(id(:,j) == i),j);
    end
    xplot1{i} = find(id1(:,i)~=0);
end
for i = 1:inurbs.number
    plot(u(xplot1{i}),B1(xplot1{i},i))
    hold on
end
% L beam
clear
clc
knots{1} = [0 0 0.5 1 1];
knots{2} = [0 0 1 1];
coefs(:,:,1) = [0 0 2
                2 0 0];
coefs(:,:,2) = [1 1 2
                2 1 1];
NURBS = NURBSmak(coefs,knots);
NURBSplot(NURBS, [100 100], 'light', 'on')
figure
NURBSKntplot(NURBS)
figure
NURBSCtrlplot(NURBS)
iknots{1} = 0.1:.1:0.9;
iknots{2} = 0.1:.1:0.9;
inurbs = NURBSkntins(NURBS,iknots);
figure
NURBSplot(inurbs, [100 100], 'light', 'on')
figure
NURBSKntplot(inurbs)
figure
NURBSCtrlplot(inurbs)
% cantilever beam method 1
clear
clc
knots1 = [0 0 0 0.5 0.5 1 1 1];
w = 1/sqrt(2);
coefs1 = [1 1 2 2 2
         0 1 1 1 2
         0 0 0 0 0
         1 w 1 1 1];
coefs1(1,:) = coefs1(1,:).*coefs1(4,:);
coefs1(2,:) = coefs1(2,:).*coefs1(4,:);
coefs1(3,:) = coefs1(3,:).*coefs1(4,:);
NURBS1 = NURBSmak(coefs1,knots1);
NURBSplot(NURBS1, 100, 'light', 'on')
knots2 = [0 0 1 1];
coefs2 = [0 0
          0 2];
NURBS2 = NURBSmak(coefs2,knots2);
NURBSplot(NURBS2, 100, 'light', 'on')
srf = NURBSRuled(NURBS1, NURBS2);
NURBSplot(srf, [100 100], 'light', 'on')
figure
NURBSKntplot(srf)
figure
NURBSCtrlplot(srf)
% method 2
clear
clc
knots{1} = [0 0 0 0.5 0.5 1 1 1];
knots{2} = [0 0 1 1];
w = 1/sqrt(2);
coefs(:,:,1) = [1 1 2 2 2
                0 1 1 1 2
                0 0 0 0 0
                1 w 1 1 1];
coefs(:,:,2) = [0 0 0 1 2
                0 1 2 2 2
                0 0 0 0 0
                1 1 1 1 1];
coefs(1,:,:) = coefs(1,:,:).*coefs(4,:,:);
coefs(2,:,:) = coefs(2,:,:).*coefs(4,:,:);
coefs(3,:,:) = coefs(3,:,:).*coefs(4,:,:);
NURBS = NURBSmak(coefs,knots);
NURBSplot(NURBS, [100 100], 'light', 'on')
figure
NURBSKntplot(NURBS)
figure
NURBSCtrlplot(NURBS)
% iknots{1} = [0.1 0.2 0.3 0.4 0.6 0.7 0.8 0.9];
% iknots{2} = [0.2 0.4 0.6 0.8];
% inurbs = NURBSkntins(NURBS,iknots);
% NURBSplot(inurbs, [100 100], 'light', 'on')
% figure
% NURBSKntplot(inurbs)
% figure
% NURBSCtrlplot(inurbs)
% patch 1
clear
clc
knots1{1} = [0 0 0 0.5 0.5 1 1 1];
knots1{2} = [0 0 1 1];
w = 1/sqrt(2);
coefs1(:,:,1) = [1 1 0 0 0
                0 1 1 1 2
                0 0 0 0 0
                1 w 1 1 1];
coefs1(:,:,2) = [2 2 2 1 0
                0 1 2 2 2
                0 0 0 0 0
                1 1 1 1 1];
coefs1(1,:,:) = coefs1(1,:,:).*coefs1(4,:,:);
coefs1(2,:,:) = coefs1(2,:,:).*coefs1(4,:,:);
coefs1(3,:,:) = coefs1(3,:,:).*coefs1(4,:,:);
NURBS1 = NURBSmak(coefs1,knots1);
NURBS1 = NURBSExtrude(NURBS1,[0 0 2]);
% patch 2
knots2{1} = [0 0 0 0.5 0.5 1 1 1];
knots2{2} = [0 0 1 1];
coefs2(:,:,1) = [-1 -1 0 0 0
                  0  1 1 1 2
                  0  0 0 0 0
                  1  w 1 1 1];
coefs2(:,:,2) = [-2 -2 -2 -1 0
                  0  1  2  2 2
                  0  0  0  0 0
                  1  1  1  1 1];
coefs2(1,:,:) = coefs2(1,:,:).*coefs2(4,:,:);
coefs2(2,:,:) = coefs2(2,:,:).*coefs2(4,:,:);
coefs2(3,:,:) = coefs2(3,:,:).*coefs2(4,:,:);
NURBS2 = NURBSmak(coefs2,knots2);
NURBS2 = NURBSExtrude(NURBS2,[0 0 2]);
% patch 3
knots3{1} = [0 0 0 0.5 0.5 1 1 1];
knots3{2} = [0 0 1 1];
coefs3(:,:,1) = [-1 -1  0  0  0
                  0 -1 -1 -1 -2
                  0  0  0  0  0
                  1  w  1  1  1];
coefs3(:,:,2) = [-2 -2 -2 -1  0
                  0 -1 -2 -2 -2
                  0  0  0  0  0
                  1  1  1  1  1];
coefs3(1,:,:) = coefs3(1,:,:).*coefs3(4,:,:);
coefs3(2,:,:) = coefs3(2,:,:).*coefs3(4,:,:);
coefs3(3,:,:) = coefs3(3,:,:).*coefs3(4,:,:);
NURBS3 = NURBSmak(coefs3,knots3);
NURBS3 = NURBSExtrude(NURBS3,[0 0 2]);
% patch 4
knots4{1} = [0 0 0 0.5 0.5 1 1 1];
knots4{2} = [0 0 1 1];
coefs4(:,:,1) = [1  1  0  0  0
                0 -1 -1 -1 -2
                0  0  0  0  0
                1  w  1  1  1];
coefs4(:,:,2) = [2  2  2  1  0
                0 -1 -2 -2 -2
                0  0  0  0  0
                1  1  1  1  1];
coefs4(1,:,:) = coefs4(1,:,:).*coefs4(4,:,:);
coefs4(2,:,:) = coefs4(2,:,:).*coefs4(4,:,:);
coefs4(3,:,:) = coefs4(3,:,:).*coefs4(4,:,:);
NURBS4 = NURBSmak(coefs4,knots4);
NURBS4 = NURBSExtrude(NURBS4,[0 0 2]);
% plot four patches
figure
hold on
NURBSplot(NURBS1, [100 100 100], 'light', 'on')
NURBSplot(NURBS2, [100 100 100], 'light', 'on')
NURBSplot(NURBS3, [100 100 100], 'light', 'on')
NURBSplot(NURBS4, [100 100 100], 'light', 'on')
figure
hold on
NURBSKntplot(NURBS1)
NURBSKntplot(NURBS2)
NURBSKntplot(NURBS3)
NURBSKntplot(NURBS4)
figure
hold on
NURBSCtrlplot(NURBS1)
NURBSCtrlplot(NURBS2)
NURBSCtrlplot(NURBS3)
NURBSCtrlplot(NURBS4)