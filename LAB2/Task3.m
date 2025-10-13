im1=imread("dinosaur0.png");
im2=imread("dinosaur5.png");
load("dino_Ps","P");
figure(1);image([im1 im2]);
C1=P{1}; % The camera matrix corresponding to image 1
C2=P{6}; % The camera matrix corresponding to image 2
% Use the expression for the fundamental matrix that you derived in prepara-
% tory exercise 2:

C1_center = null(C1);
C2_center = null(C2);
e12 = C1 * C2_center;
e21 = C2 * C1_center;
e21x = liu_crossop(e21);

F21 = e21x * C2 * pinv(C1);

[y1,y2]=correspondences_select(im1,im2);

y1(end+1, :) = 1;
y2(end+1, :) = 1;
%%

l2 = F21 * y1;

l1 = F21' * y2;

for ix=1:size(y1,2)
    l1(:,ix)=-l1(:,ix)/norm(l1(1:2,ix))*sign(l1(3,ix));
    l2(:,ix)=-l2(:,ix)/norm(l2(1:2,ix))*sign(l2(3,ix));
end

figure(2);clf;
subplot(1,2,1);image(im1);hold on;
subplot(1,2,2);image(im2);hold on;
for k=1:size(y1,2)
    subplot(1,2,1);plot(y1(1,k),y1(2,k));drawline(l1(:,k));
    subplot(1,2,2);plot(y2(1,k),y2(2,k));drawline(l2(:,k));
end

m=abs(sum(y1.*l1))
h=abs(sum(y2.*l2))

[U, S, V] = svd(F21);
ee21 = U(:,3);
ee21 = ee21/ee21(3, :)
ee12 = V(:,3);
ee12 = ee12/ee12(3, :)

%% Loop & Zhang

[h, w, ~] = size(im2);

lambda = -5:0.01:5;
dist = LoopZhangDistortion(ee12,ee21,w,h,lambda);

figure(3);plot(lambda,dist);
set(gca,'YScale','log');grid on;
lmin = lambda(dist==min(dist)) %Print minimum lambda

lambda = -1.25; % Insert your value here
w1=liu_crossop(e12)*[lambda 1 0]';
w1=w1/w1(3);
w2=F21*[lambda 1 0]';
w2=w2/w2(3);
Hp1=[1 0 0;0 1 0;w1'];
Hp2=[1 0 0;0 1 0;w2'];

vcp=0;
Hr1=[F21(3,2)-w1(2)*F21(3,3) w1(1)*F21(3,3)-F21(3,1) 0;
     F21(3,1)-w1(1)*F21(3,3) F21(3,2)-w1(2)*F21(3,3) F21(3,3)+vcp;
     0 0 1];
Hr2=[w2(2)*F21(3,3)-F21(2,3) F21(1,3)-w2(1)*F21(3,3) 0;
     w2(1)*F21(3,3)-F21(1,3) w2(2)*F21(3,3)-F21(2,3) vcp;
     0 0 1];

x1_rect = Hr1*Hp1*y1(:, 1);
x2_rect = Hr2*Hp2*y2(:, 1);

x1_rect = x1_rect / x1_rect(3,:);
x2_rect = x2_rect / x2_rect(3,:);

disp(x1_rect(2,:))
disp(x2_rect(2,:))

%% Rectifying images

flip = [-1 0 0; 0 -1 0; 0 0 1];

H1 = Hr1 * Hp1;
H2 = Hr2 * Hp2;

H1 = flip*H1;
H2 = flip*H2;

oldcorners=[1 w w 1;1 1 h h];
newcorners1=map_points(H1,oldcorners);
newcorners2=map_points(H2,oldcorners);
mincol=min([newcorners1(1,:) newcorners2(1,:)]);
minrow=min([newcorners1(2,:) newcorners2(2,:)]);
T=[1 0 -mincol+1;0 1 -minrow+1;0 0 1]
newcorners1=map_points(T*H1,oldcorners);
newcorners2=map_points(T*H2,oldcorners);
maxcol=max([newcorners1(1,:) newcorners2(1,:)]);
maxrow=max([newcorners1(2,:) newcorners2(2,:)]);

T=inv(diag([maxcol/w maxrow/h 1]))*T

imr1=image_resample(double(im1),T*H1,h,w);
imr2=image_resample(double(im2),T*H2,h,w);
figure(4);image(uint8([imr1 imr2]));

map_points(T*H2,y2(1:2,:))
map_points(T*H1,y1(1:2,:))