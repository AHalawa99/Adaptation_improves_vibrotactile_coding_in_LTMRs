function r = Gaussian(spiketimes,deltat,slide)

slides = 0:slide:32; sigma = deltat;
r = zeros(1, length(slides));
for t = 1:length(slides)
    result = 0;
    for i = 1:length(spiketimes)
        time = slides(t); mean = spiketimes(i);
        result = result + Window(time, mean, sigma);
    end
    r(t) = result;
end
end

function result = Window(time, mean, sigma)
result = 1/(sigma)*1/(sqrt(2*pi))*exp(-(time - mean)^2/(2*sigma^2));
end