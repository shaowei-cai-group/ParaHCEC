#include "prs.h"
#include <bits/stdc++.h>

int main(int argc, char **argv) {
    printf("c use PRS to solve\n");
    light* S = prs_init(1);
    prs_add(S, 1);
    prs_add(S, 2);
    prs_add(S, 0);
    prs_add(S, -1);
    prs_add(S, 3);
    prs_add(S, 0);
    prs_add(S, -2);
    prs_add(S, -3);
    prs_add(S, 0);
    int result = prs_solve(S);
    prs_release(S);
    printf("c %d\n", result);
    return 0;
}