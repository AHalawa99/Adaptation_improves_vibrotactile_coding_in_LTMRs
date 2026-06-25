clear
for NEWEDGES = [true, false]
    load('/MATLAB Drive/Adaptation/OldStuff/Data/neurons.mat')
    frequencies = [10;20;30;40;50;70;100;120;160;200;250;300];
    amplitudes = [3;3.5;4;4.5];
    sigmas = [0, 0.06];
    F = length(frequencies);
    A = length(amplitudes);
    S = length(sigmas);
    Nneur = length(neurons);
    XYs = cell(30,2,Nneur,S);
    if NEWEDGES
        edges = logspace(log(1)/log(10),log(100)/log(10),21);
    else
        edges = logspace(log(1)/log(10),log(100)/log(10),11);
    end
    
    for s_i = 1:S
        sig = sigmas(s_i);
        for s = 1:30
            for n_i = 1:Nneur
                n = neurons(n_i);       
                for f = 1:F
                    freq = frequencies(f);
                    for a = 1:A
                        amp = amplitudes(a);
                        for ten_inasecond = 1:10
                            try
                                spiketimes_unjit = n.getspikesthatsecond(freq,amp,s) - s + 1;
                                if s > 1
                                    spiketimes = jitter(spiketimes_unjit, sig, freq);
                                else
                                    spiketimes = spiketimes_unjit;
                                end
                                n_spikes = length(spiketimes);
                                
                                ISIALL = zeros(n_spikes-1,1);
                                for ii = 1:n_spikes-1
                                    ISIALL(ii) = (spiketimes(ii+1) - spiketimes(ii)) * 1000;
                                end
                                
                                ISIvec = [];
                                for iii = 2:n_spikes %Only the second neuron has to be in the 100ms period!
                                    if ((spiketimes(iii)>((ten_inasecond-1)*0.1))&&(spiketimes(iii)<=ten_inasecond*0.1))
                                        ISIvec = cat(1,ISIvec,ISIALL(iii-1));
                                    end
                                end
                            catch
                                ISIvec = [];
                            end
                            
                            h = histcounts(ISIvec,edges);
                            if ((f==1)&&(a==1)&&(ten_inasecond==1))
                                X = h;
                                Y = 1;
                            else
                                X = cat(1,X,h);
                                Y = cat(1,Y,f + (a-1)*12);
                            end
                        end
                    end
                end
                XYs{s,1,n_i,s_i} = X; XYs{s,2,n_i,s_i} = Y;
            end
        end
    end
        
    clearvars -except XYs NEWEDGES
    
    if NEWEDGES
        save('postRev_unpooled__allcells_jittered_newedges.mat')
    else
        save('postRev_unpooled__allcells_jittered.mat')
    end
end

function noisey_spiketimes = jitter(spiketimes, sigma, freq)
    %Spiketimes for a single second, betwen 0 and 1
    %in seconds
    nn = length(spiketimes);
    noise_in_ratios = sigma .* randn(nn,1);
    cyclelength = 1/freq; %in seconds
    noisey_spiketimes = spiketimes + (cyclelength .* noise_in_ratios);
    noisey_spiketimes = sort(noisey_spiketimes);
end