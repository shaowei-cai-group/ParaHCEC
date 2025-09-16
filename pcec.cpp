#include "sweep.hpp"
#include "aiger.h"
#include "bitset.h"
#include <unordered_map>


bool Sweep::_simulate(Bitset** result, int len_size, int id) {
    
    if (len_size < (1 << maxR)) puts("used extra mem\n");
    for (int i = 1; i <= maxvar; i++) 
        used_var[id][i] = 0, fanouts[id][i] = inv_C[i].size();
    for (int i = 1; i <= gate.size(); i++) 
        counter[id][i] = 0; 
    int l = 1, r = 0;
    for(int i = 0; i < epcec_in.size(); i++) {
        assert(active[epcec_in[i]]);
        queue[id][++r] = epcec_in[i];
        used_var[id][epcec_in[i]] = 2;
    }
    
    int o = output >> 1;
    while(l <= r) {
        int u = queue[id][l++];
        int flag = 1;
        for (int i = 0; i < epcec_out.size(); i++)
            if (!used_var[id][epcec_out[i]]) {flag = 0; break;}
        if (flag) break;
        for(int i = 0; i < inv_C[u].size(); i++) {
            int c = inv_C[u][i];
            if (++counter[id][c] != gate[c].ins) continue;
            int v = abs(gate[c].out);
            if (!active[v]) continue;
            if (var_stamp[v] != stamp) continue;
            
            queue[id][++r] = v, used_var[id][v] = 1;
            if (len_size < (1 << maxR)) {
                result[v] = new Bitset();
                result[v] -> allocate(len_size);
            }
            if (gate[c].ins == 1) {
                int l1 = gate[c][0], v1 = abs(l1);
                result[v]->eqs(*result[v1], sign(gate[c].out) * sign(l1));
                fanouts[id][v1]--;
                continue;    
            }
            int l1 = gate[c][0], l2 = gate[c][1];
            int v1 = abs(l1), v2 = abs(l2);
            if (gate[c].type == And)
                result[v]->ands(*result[v1], *result[v2], gate[c].out, l1, l2);
            else if (gate[c].type == Xor)
                result[v]->xors(*result[v1], *result[v2], gate[c].out, l1, l2);
            fanouts[id][v1]--;
            fanouts[id][v2]--;
        }
    }

    bool res = true;
    if (epcec_out.size() == 2) {
        Bitset* bitx = result[epcec_out[0]];
        Bitset* bity = result[epcec_out[1]];
        for (int i = 0; i < bitx -> m_size; i++)
            if (bitx->array[i] != bity->array[i]) {res = false; break;}
    } 
    else {
        Bitset& bit = *result[o];
        if (output & 1) bit.flip();
        for(int i = 0; i < bit.m_size; i++)
            if (bit.array[i] != 0) res = false;
        if(!res) {
            for (int i = 0; i < bit.m_size * 64; i++) {
                if (bit[i] == 0) continue;
                int input_vector[inputs];
                for(int j=0; j<inputs; j++) {
                    input_vector[j] = (*result[input[j]])[i];
                }
                is_sat = true;
                print_result_and_exit("c find answer by epcec !", input_vector);
            }
        }
    }
    return res;
}

BitsetPool global_pool;

bool Sweep::pcec() {
    auto clk_st = std::chrono::high_resolution_clock::now();
    int R, w;
    if(rounds > 20) {
        rounds = 1 << (rounds - 20);
        R = 20;
    } else {
        R = rounds;
        rounds = 1;
    }
    w = 1ll << R;

    global_pool.init(w);
    Bitset** result = new Bitset*[maxvar + 1];
    
    vec<int> zero, one;
    std::queue<int> q;
    
    Bitset A, B;  //A = 0, B = 1;
    A.allocate(w); A.set(); A.hash();
    B.allocate(w); B.reset(); B.hash();
    ull one_val = A.hashval;
    ull zero_val = B.hashval;
    // printf("%llu %llu\n", zero_val, one_val);
    int o = output >> 1;

    std::vector<std::vector<int>> classes;
    classes.push_back(std::vector<int>());

    for(int i=1; i<=maxvar; i++) {
        int c = cell[i].gate;
        if (!c || gate[c].type == UNUSE) continue;
        classes[0].push_back(i);
    }

    int *fanouts = new int[maxvar + 1];
    
    for(int rd=0; rd<rounds; rd++) {
        
        std::unordered_map<int, ull> HashV;
        
        for (int i = 1; i <= maxvar; i++) {
            topo_counter[i] = 0;
            fanouts[i] = inv_V[i].size();
        }

        global_pool.clear();

        for(int i=0; i<inputs; i++) {
            int input_var = input[i];
            result[input_var] = global_pool.allocate();
            result[input_var]->random();
            result[input_var]->hash();
            HashV[input_var] = result[input_var]->hashval;
            q.push(input_var);
        }
        while(!q.empty()) {     
            int u = q.front();
            q.pop();
            for(int i = 0; i < inv_C[u].size(); i++) {
                int c = inv_C[u][i];
                int v = abs(gate[c].out);
                topo_counter[c]++;
                assert(gate[c].ins == 2);
                if(topo_counter[c] == gate[c].ins) {
                    q.push(v);
                    result[v] = global_pool.allocate();
                    int l1 = gate[c][0], l2 = gate[c][1];
                    int v1 = abs(l1), v2 = abs(l2);

                    // try to release mem space
                    fanouts[v1]--;
                    fanouts[v2]--;
                    if(fanouts[v1] == 0 && !is_input[v1]) global_pool.release(result[v1]);
                    if(fanouts[v2] == 0 && !is_input[v2]) global_pool.release(result[v2]);

                    if (gate[c].type ==  And)
                        result[v]->ands(*result[v1], *result[v2], gate[c].out, l1, l2);
                    else if (gate[c].type ==  Xor)
                        result[v]->xors(*result[v1], *result[v2], gate[c].out, l1, l2);
                    result[v]->hash();
                    ull hval = result[v]->hashval;
                    HashV[v] = hval;
                    if (hval == zero_val && v != o) {
                        if (*result[v] == B) zero.push(v);
                    }
                    else if (hval == one_val && v != o) {
                        if (*result[v] == A) one.push(v);
                    }
                }
                
            }
        }


        std::vector<std::vector<int>> _classes;
        for(int i=0; i<classes.size(); i++) {
            std::vector<int> &c = classes[i];
            std::unordered_map<ull, std::vector<int>> mp;
            for(int j=0; j<c.size(); j++) {
                int var = c[j];
                mp[HashV[var]].push_back(var);
            }

            for(auto& [k, v] : mp) {
                if(v.size() <= 1) continue;
                if(v.size() >= 20) {
                    continue;
                }
                _classes.push_back(v);
            }
        }

        classes = _classes;

        Bitset& res = *result[o];
        if (output & 1) res.flip();
        for(int i=0; i<w; i++) {
            if(res[i] == 0) continue;
            int input_vector[inputs];
            for(int j=0; j<inputs; j++) {
                input_vector[j] = (*result[input[j]])[i];
            }
            is_sat = true;
            print_result_and_exit("c find answer by pcec!", input_vector);
        }
    }

    analyze_result:

    delete result;
    delete fanouts;


    for(auto& V : classes) {
        for (int j = 0; j < V.size(); j++) {
            for(int k = j+1; k <V.size(); k++) {
                equal_pairs.push_back(std::make_pair(std::max(topo_index[V[j]], topo_index[V[k]]), std::make_pair(V[j], V[k])));
            }
        }
    }
    
    sort(equal_pairs.begin(), equal_pairs.end());
    return true;
}

bool Sweep::seq_CEC() {    
    // printf("use time: %d\n\n", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - clk_st).count());    
    // printf("c sequential mode\n");
    // printf("c checkpair (%d, %d) (size: %d %d)\n", 992, 993, size[992], size[993]);
    // int resc = seq_check_var_equal(992, 993);
    // printf("res is %d, use time: %d\n\n", resc, std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - clk_st).count());  
    info.pairs = equal_pairs.size();  
    task_sign = new int[equal_pairs.size()];
    for (int i = 0; i < equal_pairs.size(); i++) task_sign[i] = -1;
    // pre_seq_CEC();
    for(int i=0; i<equal_pairs.size(); i++) {
        auto clk_ste = std::chrono::high_resolution_clock::now();
        if (task_sign[i] != -1) continue;
        this_epcec = 0;
        auto& pr = equal_pairs[i];
        int eq = -1;
        int x = pr.second.first, y = pr.second.second;
        printf("c [%d/%d] trying to prove equivalance of pair (%d, %d) (size: %d %d)\n", i+1, equal_pairs.size(), x, y, size[x], size[y]);
        if (!active[x] || !active[y]) {
            printf("c can skip cs not active +++++++++++++++++++++++++++\n");
            info.pairs_act++;
            continue;
        }
        int mx = M[size[x]], my = M[size[y]];
        int c1 = cell[x].gate, c2 = cell[y].gate;
        if (mx == my && mx) {
            int px = verified_pairs[mx].first;
            int py = verified_pairs[mx].second;
            if ((check_var_struct(x, px) && check_var_struct(y, py)) || 
                (check_var_struct(y, px) && check_var_struct(x, py))) {
                info.pairs_stru++;
                eq = 1;
                printf("c can skip cs struct equal =============================\n");
                goto verified;
            }
        }

        if (gate[c1].type == gate[c2].type && gate[c1].ins) {
            int a = gate[c1][0], b = gate[c1][1], c = gate[c2][0], d = gate[c2][1];
            if (a == c && b == d) eq = 1;
            if (a == d && b == c) eq = 1;

            if (eq == 1) {
                info.pairs_fanin++;
                printf("c can skip cs fanin equal ******************************\n");
                goto verified;
            }

        }
        eq = seq_check_var_equal(x, y);
        if (this_epcec == 1)
            printf("c use epcec proving result(is equal): %d\n", eq);
        else
            printf("c use SAT proving result(is equal): %d\n", eq);

verified:
        double use_time = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - clk_ste).count() * 0.001;
        if (this_epcec == 1) {
            info.pairs_ec++;
            info.times_ec += use_time;
        }
        else if (this_epcec == 2) {
            info.pairs_sat++;
            info.times_sat += use_time;
        }
        if(eq == 1) {
            info.pairs_ver++;
            if (this_epcec == 1) info.pairs_ec_ver++; else if (this_epcec == 2) info.pairs_sat_ver++;
            M[size[x]] = verified_pairs.size();
            M[size[y]] = verified_pairs.size();
            verified_pairs.push(std::make_pair(x, y));
            // M_pair[std::make_pair(x, y)] = 1;
            // M_pair[std::make_pair(y, x)] = 1;
            // assert(x > 0 && y > 0);
            simp_sz += merge(x, y);
        }
        
    }
    printf("c max score %.2lf\n", max_score);
    printf("c max connected %.2lf\n", max_connect);
    printf("c vars (gates) %d %d\n", info.vars, info.gates);
    printf("c pairs (non-active, struct-equal, same-fanin, epcec, sat-solver) %d %d %d %d %d %d\n", info.pairs, info.pairs_act, info.pairs_stru, info.pairs_fanin, info.pairs_ec, info.pairs_sat);
    printf("c use time (epcec, sat-solver) %.2lf %.2lf\n", info.times_ec, info.times_sat);
    printf("c verified pairs (epcec, sat-solver) %d %d %d\n", info.pairs_ver, info.pairs_ec_ver, info.pairs_sat_ver);
    int res = seq_miter();
    printf("c entire-problem: %d\n", res);
    printf("c miter time: %d\n", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - clk_st).count());

    return res;
}
