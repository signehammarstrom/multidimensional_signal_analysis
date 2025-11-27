%% Polynomial Expansion
k = 0:1:100;
s = sin(k/10);
figure(1); plot(s);

x=(-3:3)';
b0=ones(7,1);
b1=x;
b2=x.^2;
figure(2);
subplot(4,1,1);plot(b0,'-o');
subplot(4,1,2);plot(b1,'-o');
subplot(4,1,3);plot(b2,'-o');

a = exp(-x.^2/4);
figure(2);
subplot(4,1,4);plot(a,'-o');

f0 = b0.*a; f0 = f0(end:-1:1);
f1 = b1.*a; f1 = f1(end:-1:1);
f2 = b2.*a; f2 = f2(end:-1:1);

figure(3);
subplot(3,1,1);plot(f0,'-o');
subplot(3,1,2);plot(f1,'-o');
subplot(3,1,3);plot(f2,'-o');

h0 = conv(s,f0,'same');
h1 = conv(s,f1,'same');
h2 = conv(s,f2,'same');

G0 = diag(a);
B = [b0 b1 b2];
G = B'*G0*B

% Q1: The gram-matrix is not orthonormal. We have values outside the
% diagonal and the diagonal is not 1.

c = inv(G)*[h0;h1;h2];
figure(4);
subplot(3,1,1);plot(c(1,:))
subplot(3,1,2);plot(c(2,:))
subplot(3,1,3);plot(c(3,:))

% Q2: The first one looks like we expected, it should be the original
% signal which it is. The second should (the first order derivitive) be a
% scaled cosine, which it is. The last one a sine with amplitude 0.01

figure(5);
localsig=s(60-3:60+3);
reconsig=(B*c(:,60))';
diffsig=localsig-reconsig;
subplot(3,1,1);plot(localsig);
subplot(3,1,2);plot(reconsig);
subplot(3,1,3);plot(diffsig);

% Q3: They are very similar. More similar in the middle because of the
% gaussian distribution of A

%% Uncertain data

cert = double(rand(1,101)>0.5);
scert = s.*cert;
figure(6);plot(scert);


x=(-3:3)';
b0=ones(7,1);
b1=x;
b2=x.^2;
figure(2);
subplot(4,1,1);plot(b0,'-o');
subplot(4,1,2);plot(b1,'-o');
subplot(4,1,3);plot(b2,'-o');

a = exp(-x.^2/4);
figure(7);
subplot(4,1,4);plot(a,'-o');

f0 = b0.*a; f0 = f0(end:-1:1);
f1 = b1.*a; f1 = f1(end:-1:1);
f2 = b2.*a; f2 = f2(end:-1:1);

figure(8);
subplot(3,1,1);plot(f0,'-o');
subplot(3,1,2);plot(f1,'-o');
subplot(3,1,3);plot(f2,'-o');

h0 = conv(scert,f0,'same');
h1 = conv(scert,f1,'same');
h2 = conv(scert,f2,'same');

G0 = diag(a);
B = [b0 b1 b2];
G = B'*G0*B;

c = inv(G)*[h0;h1;h2];
figure(9);
subplot(3,1,1);plot(c(1,:))
subplot(3,1,2);plot(c(2,:))
subplot(3,1,3);plot(c(3,:))

figure(10);
localsig=scert(60-3:60+3);
reconsig=(B*c(:,60))';
diffsig=localsig-reconsig;
subplot(3,1,1);plot(localsig);
subplot(3,1,2);plot(reconsig);
subplot(3,1,3);plot(diffsig);

% Q1: Without the certainty function it looks bad. Our first term is quite
% similar but the derivatives get much worse, cant handle discrete
% jumps(missing data)

h0 = conv(scert,f0,'same');
h1 = conv(scert,f1,'same');

f11 = b0.*a.*b0; f11 = f11(end:-1:1);
f12 = b0.*a.*b1; f12 = f12(end:-1:1);
f22 = b1.*a.*b1; f22 = f22(end:-1:1);

G11 = conv(cert,f11,'same');
G12 = conv(cert,f12,'same');
G22 = conv(cert,f22,'same');

detG = G11.*G22-G12.^2;
c0 = (G22.*h0-G12.*h1)./detG; % inv(G)*h
c1 = (-G12.*h0+G11.*h1)./detG; 
figure(11);
subplot(2,1,1);plot(c0)
subplot(2,1,2);plot(c1)

% Q2: We calculate c by taking the inverse of G times h

% Q3: The new c0,c1 looks much smoother because of our knowledge of the uncertainty 

% Q4: The gaussian applicability is not present here

% Q5: 50% it has nice curves but missing data, higher percentage it looks
% less smooth but kinda correct we have to have atleast some data

%% Normalised averaging of images

im = double(imread('Scalespace0.png'));

figure(12);colormap(gray);imagesc(im);

cert = double(rand(size(im)) > 0.80); 
imcert = im.*cert;
figure(13);colormap(gray);imagesc(imcert);

x = ones(7,1)*(-3:3)
y = x'

a = exp(-(x.^2+y.^2)/4);
figure(14);mesh(a);

imlp = conv2(imcert, a, 'same');
figure(15);colormap(gray);imagesc(imlp);

% Q1: It did not solve for 50%, might be for the averaging in the
% applicability function. We have no knowledge of which pixels that are
% removed

G = conv2(cert, a, 'same'); 
c = imlp./G;
figure(16);colormap(gray);imagesc(c);

% Q2:  This reault is much better then before. G includes the information
% about where the missing pixels are and can from that reconstruct the
% image

w = 1;
a = exp(-(x.^2+y.^2)/w);
imlp = conv2(imcert, a, 'same');
G = conv2(cert, a, 'same'); 
c = imlp./G;
figure(17);colormap(gray);imagesc(c);

w = 4;
a = exp(-(x.^2+y.^2)/w);
imlp = conv2(imcert, a, 'same');
G = conv2(cert, a, 'same'); 
c = imlp./G;
figure(18);colormap(gray);imagesc(c);

w = 16;
a = exp(-(x.^2+y.^2)/w);
imlp = conv2(imcert, a, 'same');
G = conv2(cert, a, 'same'); 
c = imlp./G;
figure(19);colormap(gray);imagesc(c);

% Q3: For a wider function it gets much more blurry 

% Q4: over 90% you cannot really see what the picture should resemble
% without knowledge about the real image

% Q5: We have got no values in 7x7 grid used, so inverse of G is
% non-existant division by zero

% Q6: Realise the applicability function on a larger grid 

x = ones(15,1)*(-7:7)
y = x'

a = exp(-(x.^2+y.^2)/4);

imlp = conv2(imcert, a, 'same');
Ggrid = conv2(cert, a, 'same'); 
cgrid = imlp./Ggrid;
figure(20);colormap(gray);imagesc(cgrid);

% Q7: We made a larger grid for a like this