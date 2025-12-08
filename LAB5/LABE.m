% 1 ------------------------------------

% 1.1 The eigenvectors b_1,...,b_n of C are the principal components

% 1.2 The corresponfing eigenvalues are the magnitudes

% 1.3 The principal component with larger magnitude contribute more to
%       the variance of the signal than the principal component with 
%       smaller magnitude.

% 1.4 We want to compare the magnitudes in this way in order to find 
%     how many and which components are needed to describe the same 
%     signal with fewer basis components.

% 1.5 See slide 3 lecture. Minimise the expected value of the difference
%     between v and v1.

% 1.6 If m=n, k=k in the q, epsilon is the sum of all eigenvalues of C.

% 1.7 If all pixels are uncorrelated the correlation matrix will only get
%     values on the diagonal that are rougly equal since they have the 
%     same variance. Thus we expect the distribution of the eigenvalues 
%     to be uniform.

% 2 ------------------------------------
load A
size(A)

% C = A*A'; %Compute the correlation matrix C
% [e l] = eig(C); %Compute EVD of C
% [PM p] = sort(diag(l),'decend'); %Sort the eigenvalues: largest first
% PC = e(:,p); %Sort the eigenvectors in the same way

[PC S] = svd(A); %Compute SVD of A
PM = diag(S); %magnitudes are given by the singular values

figure(1);
subplot(2,1,1);plot(PM,'o');
subplot(2,1,2);plot(log(PM),'o');

% 4 significant principal components

M = 3;
figure(2);plot(diff(PM((M + 1):end)),'o');

% When increasing M by 1 and looking at the plot, we see that the
% magnitudes differs a lot when M=0,1,2,3 and when M=4 the differences 
% are very close to 0. M=4

figure(3);plot(PC(:,1)'*A,PC(:,2)'*A,'o');axis('equal');

% Normalized/Uniform

m=mean(A,2);
A0 = A - m*ones(1,size(A,2));
[PC S] = svd(A0); %Compute SVD of A0
PM = diag(S); %magnitudes are given by the singular values
figure(4);
subplot(2,1,1);plot(PM,'o');
subplot(2,1,2);plot(log(PM),'o');
figure(5);
subplot(4,1,1);plot(PC(:,1)'*A0,PC(:,2)'*A0,'o');axis('equal')
subplot(4,1,2);plot(PC(:,2)'*A0,PC(:,3)'*A0,'o');axis('equal')
subplot(4,1,3);plot(PC(:,3)'*A0,PC(:,4)'*A0,'o');axis('equal')
subplot(4,1,4);plot(PC(:,4)'*A0,PC(:,5)'*A0,'o');axis('equal')

% M=3;
% figure(6);plot(diff(PM((M + 1):end)),'o');

eigs = PM.^2; % get eigenvalues from singular values
cumsumen = cumsum(eigs);
figure(6);plot(cumsumen,'o');

% 3 principal components since the value increases for the first 3 then it
% doesnt increase that much.

% No, because the mean of the real signal is mostly along the axis of the
% first princpal component. Get one less rank --> one less principal
% component

figure(7);plot3(PC(:,1)'*A0,PC(:,2)'*A0,PC(:,3)'*A0,'o');axis('equal');

% Distribution???

% Alternative: Choose random m see what happen, 6 7 ?

figure(8);mesh(A0)
figure(9);imagesc(A0)

% No, not possible

%% 3 ------------------------------------

%im = double(imread('baboon.png')); % Choose you image here!
%im = double(imread('ploop.png'));
%im = double(imread('fingerprint.png'));
%im = double(imread('boat.png'));
im = double(imread('middlebury.png'));

size(im)
figure(10);colormap('gray');imagesc(im);
N = 8;
A = im2col(im,[N N],'distinct');
size(A)

[PC S] = svd(A); %Compute SVD of A
PM = diag(S); %magnitudes are given by the singular values
figure(11);
subplot(2,1,1);plot(PM,'o');
subplot(2,1,2);plot(log(PM),'o');

figure(12);colormap('gray');
for M=1:6,
c=PC(:,1:M)'*A; %Compute coordinates from blocks
Arec=PC(:,1:M)*c; %Reconstruct blocks from coordinates
imrec=col2im(Arec,[N N],size(im),'distinct'); %Reshape into image
subplot(2,3,M);imagesc(imrec);axis('off'); %Display image
title(sprintf('%d principal components',M)); %Set title
end

%M = 35;
%figure(13);
%c=PC(:,1:M)'*A; %Compute coordinates from blocks
%Arec=PC(:,1:M)*c; %Reconstruct blocks from coordinates
%imrec=col2im(Arec,[N N],size(im),'distinct'); %Reshape into image
%imagesc(imrec);axis('off'); %Display image
%title(sprintf('%d principal components',M)); %Set title

% baboon - 4
% fingerprint - 6
% ploop - above 6
% boat - 3

% Can see what the picture shows but details are not clear

% 35 principal components to read

figure(14);colormap('gray');
for cnt=1:6,
subplot(2,3,cnt);h=mesh(reshape(PC(:,cnt),N,N));
set(h,'edgecolor','black');axis([1 N 1 N -0.5 0.5]);
title(sprintf('principal component %d',cnt));
end


imboat = double(imread('boat.png'));
N = 8;
A = im2col(imboat,[N N],'distinct');
size(A)


[PCboat S] = svd(A); %Compute SVD of A
PM = diag(S); %magnitudes are given by the singular values

figure(15);colormap('gray');

for M=1:6,
c=PC(:,1:M)'*A; %Compute coordinates from blocks
Arec=PCboat(:,1:M)*c; %Reconstruct blocks from coordinates
imrec=col2im(Arec,[N N],size(imboat),'distinct'); %Reshape into image
subplot(2,3,M);imagesc(imrec);axis('off'); %Display image
title(sprintf('%d principal components',M)); %Set title
end

% Does not look good, because the prinipal components from the two images
% are quite different. edges look bad but the structure is good because of
% the first Principal comp. is the same.

%% 3.2
im = double(imread('boat.png'));

figure(10);colormap('gray');imagesc(im);
N = 16;
A = im2col(im,[N N],'distinct');

[PC S] = svd(A); %Compute SVD of A
PM = diag(S);

figure(16);colormap('gray');
for M=1:18,
c=PC(:,1:M)'*A; %Compute coordinates from blocks
Arec=PC(:,1:M)*c; %Reconstruct blocks from coordinates
imrec=col2im(Arec,[N N],size(im),'distinct'); %Reshape into image
subplot(3,6,M);imagesc(imrec);axis('off'); %Display image
title(sprintf('%d principal components',M)); %Set title
end

% When blocksize changes 4x4 is very good more data for each component
% 16x16 needed 16 principal components, because of less data per component

%% 3.3

im = double(imread('ploop.png')); % Choose you image here!
M = 64;

N = 8;
A = im2col(im,[N N],'distinct');
size(A)

C = A*A';        
[e l] = eig(C);
[PM p] = sort(diag(l),'descend');
PC = e(:,p);

[PC S] = svd(A);
PM = diag(S);

figure(17);
subplot(2,1,1);plot(PM,'o');
subplot(2,1,2);plot(log(PM),'o');

figure(18);colormap('gray');
for M=1:6,
c=PC(:,1:M)'*A;    %Compute coordinates from blocks
Arec=PC(:,1:M)*c;  %Reconstruct blocks from coordinates
imrec=col2im(Arec,[N N],size(im),'distinct');  %Reshape into image
subplot(2,3,M);imagesc(imrec);axis('off'); %Display image
title(sprintf('%d principal components',M)); %Set title
end



figure(19);colormap('gray');
for cnt=1:6,
subplot(2,3,cnt);h=mesh(reshape(PC(:,cnt),N,N));
set(h,'edgecolor','black');axis([1 N 1 N -0.5 0.5]);
title(sprintf('principal component %d',cnt));
end

% There is a big difference between ploop and the other images in terms of
% principal values and components.

% The reconstruction is not very good, principle components are not
% linearly dependent and does not go to zero
im = rand(512,512);

M = 8;

N = 8;
A = im2col(im,[N N],'distinct');
size(A)

C = A*A';        
[e l] = eig(C);
[PM p] = sort(diag(l),'descend');
PC = e(:,p);

%[PC S] = svd(A);
%PM = diag(S);

figure(20);
subplot(2,1,1);plot(PM,'o');
subplot(2,1,2);plot(log(PM),'o');

figure(21);colormap('gray');
c=PC(:,1:M)'*A;    %Compute coordinates from blocks
Arec=PC(:,1:M)*c;  %Reconstruct blocks from coordinates
imrec=col2im(Arec,[N N],size(im),'distinct');  %Reshape into image
imagesc(imrec);axis('off');     %Display image


figure(22);colormap('gray');
for cnt=1:6,
subplot(2,3,cnt);h=mesh(reshape(PC(:,cnt),N,N));
set(h,'edgecolor','black');axis([1 N 1 N -0.5 0.5]);
title(sprintf('principal component %d',cnt));
end

% They appeared the same with just one principal component

% ANSWER: Yes, there is no consistency, that's what we expected.
% What is the result?
%

%%

im = double(imread('boat.png')); % Choose you image here!

figure(21);colormap('gray');
A = im2col(im,[N N],'distinct');
c=PC(:,1:M)'*A;    %Compute coordinates from blocks
Arec=PC(:,1:M)*c;  %Reconstruct blocks from coordinates
imrec=col2im(Arec,[N N],size(im),'distinct');  %Reshape into image
imagesc(imrec);axis('off');     %Display image

% We can se what picture it is, but compared to how many M were
% needed previously its bad.

%% Use nataural image to reconstruct rand image

im = double(imread('taxi.png')); % Choose you image here!
M = 8;

N = 8;
A = im2col(im,[N N],'distinct');
size(A)

C = A*A';        
[e l] = eig(C);
[PM p] = sort(diag(l),'descend');
PC = e(:,p);

[PC S] = svd(A);
PM = diag(S);

figure(22);
subplot(2,1,1);plot(PM,'o');
subplot(2,1,2);plot(log(PM),'o');

figure(23);colormap('gray');
c=PC(:,1:M)'*A;    %Compute coordinates from blocks
Arec=PC(:,1:M)*c;  %Reconstruct blocks from coordinates
imrec=col2im(Arec,[N N],size(im),'distinct');  %Reshape into image
imagesc(imrec);axis('off');     %Display image



im = rand(512,512);

figure(24);colormap('gray');
A = im2col(im,[N N],'distinct');
c=PC(:,1:M)'*A;    %Compute coordinates from blocks
Arec=PC(:,1:M)*c;  %Reconstruct blocks from coordinates
imrec=col2im(Arec,[N N],size(im),'distinct');  %Reshape into image
imagesc(imrec);axis('off');     %Display image

% The previous image were more detailed.