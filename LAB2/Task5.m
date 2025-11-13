load('tridata','x','y1','y2','im1','im2','C1','C2');

figure(7);image([im1 im2]);
colormap(gray(256));hold on;

for k=1:size(y1,2)
plot(y1(2,k),y1(1,k),'ro');
plot(y2(2,k)+size(im1,2),y2(1,k),'ro');
end
hold off;

xrec=[];
for ix=1:length(y1)
    recpoint = prep12(y1(:,ix),y2(:,ix),C1,C2);
    xrec=[xrec recpoint];
end

n1 = null(C1);
n2 = null(C2);
n1 = n1/n1(4);
n2 = n2/n2(4);

figure(8);plot3(xrec(1,:),xrec(2,:),xrec(3,:),'bo'); hold on;
plot3(n1(1), n1(2), n1(3), 'ro')
plot3(n2(1), n2(2), n2(3), 'go')

errors = [];
for ix=1:length(x)
    errors = [errors norm(xrec(:,ix) - x(:, ix))];
end

meanerror = mean(errors)
stderror = std(errors)

err1 = [];
err2 = [];
x1 = C1*xrec;
x2 = C2*xrec;

for ix=1:length(xrec)
    x1(:,ix)= x1(:,ix)/x1(3,ix);
    x2(:,ix)= x2(:,ix)/x2(3,ix);
    
    err1 = [err1  norm(x1(:,ix) - y1(:,ix))];
    err2 = [err2  norm(x2(:,ix) - y2(:,ix))];
end

projmean1 = mean(err1)
projmean2 = mean(err2)

projstderr1 = std(err1)
projstderr2 = std(err2)


