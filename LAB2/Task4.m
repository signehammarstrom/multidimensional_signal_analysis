%%
im1=imread("dinosaur0.png");
im2=imread("dinosaur5.png");
load("dino_Ps","P");
figure(5);image([im1 im2]);

[y14,y24]=correspondences_select(im1,im2);


y14(end+1, :) = 1;
y24(end+1, :) = 1;

%%

F = fmatrix_nn8pa(y14, y24);

figure(6);clf;
subplot(1,2,1);image(im1);hold on;
subplot(1,2,2);image(im2);hold on;
l2=F*y14;
l1=F'*y24;
for k=1:size(y14,2)
    l1(:,k)=-l1(:,k)/norm(l1(1:2,k))*sign(l1(3,k)); %Normalise dual
    l2(:,k)=-l2(:,k)/norm(l2(1:2,k))*sign(l2(3,k)); %homog. coord.
end
for k=1:size(y14,2)
    subplot(1,2,1);plot(y14(1,k),y14(2,k),'or');drawline(l1(:,k));
    subplot(1,2,2);plot(y24(1,k),y24(2,k),'or');drawline(l2(:,k));
end
t4y1=abs(sum(y14.*l1))
t4y2=abs(sum(y24.*l2))