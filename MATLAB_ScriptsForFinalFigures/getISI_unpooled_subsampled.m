clear

for NEWEDGES = [true]

    load('/MATLAB Drive/OldStuff/Data/neurons.mat')
    frequencies = [10;20;30;40;50;70;100;120;160;200;250;300];
    amplitudes = [3;3.5;4;4.5];
    max_isis_per_100ms = [5;7;9;11;13;15;17;19;21;25];
    %max_isis_per_100ms = [15;10;15;20];
    %max_isis_per_100ms = [18;20;22;24;26;28;30];
    F = length(frequencies);
    A = length(amplitudes);
    T = length(max_isis_per_100ms);
    NUM_REPEATS = 2;
    XYs = cell(30,2,T,NUM_REPEATS);


    if NEWEDGES
        edges = logspace(log(1)/log(10),log(100)/log(10),21);
    else
        edges = logspace(log(1)/log(10),log(100)/log(10),11);
    end
    
    for repeat = 1:NUM_REPEATS
        for thresh_i = 1:T
            threshold_num = max_isis_per_100ms(thresh_i);
    
            for s = 1:30
                for f = 1:F
                    freq = frequencies(f);
                    for a = 1:A
                        amp = amplitudes(a);
            
                        for ten_inasecond = 1:10
    
                            neural_spikecell = cell(length(neurons),1);
    
                            for i = 1:length(neurons)
                                n = neurons(i);
                                try
                                    spiketimes = n.getspikesthatsecond(freq,amp,s) - s + 1;
                                    mask_current = (spiketimes > ((ten_inasecond-1) * 0.1)) & (spiketimes <= (ten_inasecond * 0.1));
                                    mask_prev = (spiketimes > ((ten_inasecond-2) * 0.1)) & (spiketimes <= ((ten_inasecond-1) * 0.1));
                                    spiketimes_prev = spiketimes(mask_prev);
                                    spiketimes_curr = spiketimes(mask_current);
    
                                    if ~isempty(spiketimes_prev)
                                        spiketimes = cat(1, spiketimes_prev(end), spiketimes_curr);
                                    else
                                        spiketimes = spiketimes_curr;
                                    end
                                    neural_spikecell{i} = spiketimes; 
                                catch
                                    neural_spikecell{i} = [];
                                end
                            end
    
                            curr_num_isis = total_isis(neural_spikecell);
                            if curr_num_isis > threshold_num

                                %create list of all spikes (neuridx, spike
                                %index)
                                spike_list = [];
                                for i = 1:length(neural_spikecell)
                                    spiketimes = neural_spikecell{i};
                                    if ~isempty(spiketimes)
                                        spike_indices = (1:length(spiketimes))';
                                        spike_list = [spike_list; repmat(i, length(spiketimes), 1), spike_indices];
                                    end
                                end


                                while curr_num_isis > threshold_num
                                    remove_idx = randi(size(spike_list, 1));
                                    neuron_idx = spike_list(remove_idx, 1);
                                    spike_idx = spike_list(remove_idx, 2);

                                    spiketimes = neural_spikecell{neuron_idx};
                                    spiketimes(spike_idx) = [];
                                    neural_spikecell{neuron_idx} = spiketimes;
                                    curr_num_isis = total_isis(neural_spikecell);

                                    % Rebuild the spike list to reflect removed spikes
                                    spike_list = [];
                                    for i = 1:length(neural_spikecell)
                                        spiketimes = neural_spikecell{i};
                                        if ~isempty(spiketimes)
                                            spike_indices = (1:length(spiketimes))';
                                            spike_list = [spike_list; repmat(i, length(spiketimes), 1), spike_indices];
                                        end
                                    end
                                end
                            end
    
                            ISIvec_allneurons = zeros(curr_num_isis,1);
                            curr_index = 1;
    
                            for i_neur = 1:length(neural_spikecell)
                                spiketimes = neural_spikecell{i_neur};
                                for i_time = 2:length(spiketimes)
                                    isi = (spiketimes(i_time) - spiketimes(i_time-1)) * 1000;
                                    ISIvec_allneurons(curr_index) = isi;
                                    curr_index = curr_index + 1;
                                end
                            end
                            assert(curr_index == curr_num_isis+1);
    
                            h = histcounts(ISIvec_allneurons,edges);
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
                XYs{s,1,thresh_i,repeat} = X; XYs{s,2,thresh_i,repeat} = Y;
            end
        end
    end
    
    clearvars -except XYs NEWEDGES
    
    if NEWEDGES
        save('ISIs_unpooled_subsampled_newedges.mat')
    else
        save('ISIs_unpooled_subsampled.mat')
    end

end


function num_isis = total_isis(neural_spikecell)
    num_isis = 0;
    n_neur = length(neural_spikecell);
    for i = 1:n_neur
        spiketimes = neural_spikecell{i};
        if isempty(spiketimes)
            isi_num = 0;
        else
            isi_num = length(spiketimes) - 1;
        end
        num_isis = num_isis + isi_num;
    end
end