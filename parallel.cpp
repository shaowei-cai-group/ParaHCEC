#include "prs/prs.h"
#include "bitset.h"
#include "sweep.hpp"
#include <omp.h>
#include <atomic>
struct thread_node {
    Sweep *s;
    int id;
    int nThreads;
};

std::atomic<int> global_res(1);

int Sweep::parallel_solve(int nThreads, int model) {
    light* S = prs_init(nThreads);
    for (int i = 0; i < cnf_solve.size(); i++) {
        prs_add(S, cnf_solve[i]);
    }
        
    int result = prs_solve(S);
    cnf_model.clear();
    cnf_model.growTo(inputs);
    if (result == 10 && model == 1) {
        for (int i = 0; i < inputs; i++) {
            int val = prs_value(S, input[i]);
            if (val > 0) cnf_model[i] = 1;
            else if (val < 0) cnf_model[i] = 0;
            else cnf_model[i] = rand() % 2;
        }  
    }
    prs_release(S);
    return result;
}

void * epcec (void *arg) {
    thread_node *t = (thread_node *) arg;
    Sweep *s = t->s;
    int num_inputs = s->epcec_in.size();
    int nThreads = t->nThreads;
    int T = t->id;
    int extra_len = num_inputs - s->maxR - nThreads;
    ull extra_values = 0;
    double s1 = 0, s2 = 0;
        while(extra_values < (1LL << (extra_len)) ) {
        for (int i = 0; i < nThreads; i++) {
            int input_var = s->epcec_in[i];
            ull val = T & (1LL << (nThreads - i - 1));
            if (val != 0) val = ~(val = 0);
            for(int j=0; j<s->result[T][input_var]->m_size; j++) {
                s->result[T][input_var]->array[j] = val;
            }
        }
        for (int i = nThreads; i < nThreads + extra_len; i++) {
            int input_var = s->epcec_in[i];
            ull val = extra_values & (1LL << (nThreads + extra_len - i - 1));
            if(val != 0) val = ~(val = 0);

            for(int j=0; j<s->result[T][input_var]->m_size; j++) {
                s->result[T][input_var]->array[j] = val;
            }
        }
        int sz = 1 << s->maxR;
        int unit = sz;
        for (int i = nThreads + extra_len; i < num_inputs; i++) {
            int input_var = s->epcec_in[i];
            unit >>= 1;
            if(unit >= 64) {
                const ull all_zero = 0;
                const ull all_one = ~all_zero;
                s->result[T][input_var]->array[0] = all_zero;
                for (int j = 0; j < sz / 64; j++) {
                    int value = (j * 64 / unit) % 2;
                    if (value) s->result[T][input_var]->array[j] = all_one;
                    else s->result[T][input_var]->array[j] = all_zero;
                }
            } else {
                for (int j = 0; j < 64; j++) {
                    int value = (j >> (num_inputs - i - 1)) & 1;
                    if (value) s->result[T][input_var]->reset(j);
                    else s->result[T][input_var]->set(j);
                }
                
                for(int j = 1; j < sz / 64; j++) {
                    s->result[T][input_var]->array[j] = s->result[T][input_var]->array[0];
                }
            }
        }
        int res = s->_simulate(s->result[T], 1 << s->maxR, T);
        extra_values++;
        
        if (!res) global_res = 0;
        if (global_res == 0) break;
    }
    return NULL;
}

int Sweep::parallel_epcec(int nThreads) { // threads number: (1 << nThreads)
    int num_inputs = epcec_in.size();
        if (num_inputs <= 6) {
        Bitset** result = new Bitset*[maxvar + 1];
        for(int i = 0; i < num_inputs; i++) {
            result[epcec_in[i]] = new Bitset();
            result[epcec_in[i]] -> allocate(1LL << 6);
        }
        for(int i = 0; i < num_inputs; i++) {
            ull s = 0;
            for(int j = 0; j < (1LL << num_inputs); j++) {
                s <<= 1;
                if(j & (1 << (num_inputs - i - 1))) {
                    s |= 1;
                }
            }
            result[epcec_in[i]]->array[0] = s;
        }
        return _simulate(result, 1 << 6, 0);
    }

    else if(num_inputs < maxR) {
        Bitset** result = new Bitset*[maxvar + 1];
        for(int i = 0; i < num_inputs; i++) {
            result[epcec_in[i]] = new Bitset();
            result[epcec_in[i]] -> allocate(1LL << num_inputs);
        }
        int sz = 1 << epcec_in.size();
        int unit = sz;
        for(int i = 0; i < epcec_in.size(); i++) {
            int input_var = epcec_in[i];
            unit >>= 1;
            if(unit >= 64) {
                const ull all_zero = 0;
                const ull all_one = ~all_zero;
                for(int j = 0; j < sz/64; j++) {
                    int value = (j * 64 / unit) % 2;
                    if (value) result[input_var]->array[j] = all_one;
                    else result[input_var]->array[j] = all_zero;
                }
            } else {
                for(int j = 0; j < 64; j++) {
                    int value = (j >> (num_inputs - i - 1)) & 1;
                    if (value) result[input_var]->reset(j);
                    else result[input_var]->set(j);
                }
                
                for(int j = 1; j < sz / 64; j++) {
                    result[input_var]->array[j] = result[input_var]->array[0];
                }
            }
        }
        return _simulate(result, 1 << num_inputs, 0);
    } 
    if (maxR > num_inputs - nThreads)
        nThreads = num_inputs - maxR;
    pthread_t *ptr;
    ptr = new pthread_t[1 << nThreads];
    for (int i = 0; i < (1 << nThreads); i++) {
        thread_node *t = new thread_node();
        t->s = this;
        t->id = i;
        t->nThreads = nThreads;
        pthread_create(&ptr[i], NULL, epcec, t);
    }       
    for (int i = 0; i < (1 << nThreads); i++) {
        pthread_join(ptr[i], NULL);
    }    
    delete []ptr;
    if (global_res == 0) puts("c not verify\n");
    if (global_res == 0) return false;
    else return true;
}
