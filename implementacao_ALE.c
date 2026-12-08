/*
 * implementacao_ALE.c - Metodo ALE (Hirt, Amsden & Cook, 1974) - versao 1D simplificada
 *
 * Problema: gas ideal em um tubo fechado a esquerda e comprimido por um
 * pistao a direita. Cada ciclo de tempo tem as tres fases do metodo original:
 *   Fase 1 - atualizacao Lagrangeana explicita (viscosidade artificial)
 *   Fase 2 - iteracao implicita de pressao (estilo ICE, Newton local)
 *   Fase 3 - rezoneamento da malha + advecao conservativa (donor cell)
 *
 * Compilar:  gcc -O2 -o implementacao_ALE implementacao_ALE.c -lm
 * Executar:  ./implementacao_ALE [N] [alpha] [v_pistao] [t_final] [cfl] [ascii]
 *   ex.:     ./implementacao_ALE 50 1.0 -100 0.002 0.5 1 e ./implementacao_ALE 50 0.0 -100 0.002 0.5 1
 *
 * Saidas: saida/quadro_XXXX.dat (perfis), saida/malha.dat (trajetorias
 *         dos nos), saida/info.gp (metadados para o gnuplot)
 */

 /*
 
    Referência analítica (pistão a −100 m/s): choque com Mach ≈ 1,191, 
    velocidade ≈ 407 m/s, pressão pós-choque ≈ 148,8 kPa e densidade pós-choque ≈ 1,591 kg/m³. 
    Em t = 2 ms, o choque deve estar em x ≈ 0,186 m e o pistão em x = 0,80 m. 
    O programa imprime essa comparação ao final.

    Simplificações em relação ao original: o problema é unidimensional, 
    a viscosidade física é substituída por viscosidade artificial de von Neumann–Richtmyer, 
    e não há condução térmica nem gravidade. A advecção é feita por células doadoras (upwind), 
    como no artigo.
 
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _WIN32
  #include <windows.h>
  #include <direct.h>
  #define DORMIR_MS(ms) Sleep(ms)
  #define CRIAR_DIR(d)  _mkdir(d)
#else
  #include <unistd.h>
  #include <sys/stat.h>
  #define DORMIR_MS(ms) usleep((ms) * 1000)
  #define CRIAR_DIR(d)  mkdir(d, 0755)
#endif

#define GAMA      1.4     /* razao de calores especificos (ar)        */
#define CQ        2.0     /* viscosidade artificial quadratica        */
#define CL        0.3     /* viscosidade artificial linear            */
#define OMEGA     1.0     /* fator de relaxacao da iteracao de pressao */
#define TOL       1e-9    /* tolerancia relativa do residuo           */
#define MAX_ITER  500
#define NQUADROS  120     /* numero de quadros salvos para animacao   */

static double eos(double rho, double e) { return (GAMA - 1.0) * rho * e; }

static double *vetor(int n)
{
    double *v = calloc((size_t)n, sizeof(double));
    if (!v) { fprintf(stderr, "Erro: memoria insuficiente\n"); exit(1); }
    return v;
}

/* Velocidades e posicoes Lagrangeanas para um campo de pressao (linhas 20-24) */
static void passo_lagrangeano(int N, double dt, double up, const double *x,
                              const double *ut, const double *M,
                              const double *pit, double *uL, double *xL)
{
    uL[0] = 0.0;                      /* parede fixa                  */
    uL[N] = up;                       /* pistao: velocidade prescrita */
    for (int i = 1; i < N; i++)
        uL[i] = ut[i] - dt * (pit[i] - pit[i-1]) / M[i];
    for (int i = 0; i <= N; i++)
        xL[i] = x[i] + dt * uL[i];
}

static void salvar_quadro(int k, double t, int N, const double *x,
                          const double *u, const double *rho,
                          const double *p, const double *e)
{
    char nome[64];
    snprintf(nome, sizeof nome, "saida/quadro_%04d.dat", k);
    FILE *f = fopen(nome, "w");
    if (!f) return;
    fprintf(f, "# x_centro rho u_centro p e t\n");
    for (int c = 0; c < N; c++)
        fprintf(f, "%.6e %.6e %.6e %.6e %.6e %.6e\n",
                0.5 * (x[c] + x[c+1]), rho[c], 0.5 * (u[c] + u[c+1]),
                p[c], e[c], t);
    fprintf(f, "\n\n# nos: x u\n");
    for (int i = 0; i <= N; i++)
        fprintf(f, "%.6e %.6e\n", x[i], u[i]);
    fclose(f);
}

static void salvar_malha(FILE *fm, double t, int N, const double *x)
{
    fprintf(fm, "%.6e", t);
    for (int i = 0; i <= N; i++) fprintf(fm, " %.6e", x[i]);
    fprintf(fm, "\n");
}

/* Animacao simples no terminal: perfil de pressao + posicao dos nos */
static void desenhar_ascii(double t, int passo, int N, const double *x,
                           const double *p, double pmax, double alpha,
                           double L0)
{
    enum { W = 70, H = 15 };
    char linha[W + 1];
    int cel[W];
    int c = 0;

    for (int j = 0; j < W; j++) {
        double xp = (j + 0.5) * L0 / W;
        while (c < N - 1 && x[c+1] < xp) c++;
        cel[j] = (xp <= x[N]) ? c : -1;
    }
    printf("\033[H\033[2J");
    printf("ALE 1D (Hirt-Amsden-Cook simplificado)  alpha=%.2f  N=%d\n", alpha, N);
    printf("passo=%d   t=%.4f ms   escala de pressao: topo=%.0f kPa\n\n",
           passo, t * 1e3, pmax / 1e3);
    for (int r = H; r >= 1; r--) {
        for (int j = 0; j < W; j++) {
            if (cel[j] < 0) { linha[j] = '.'; continue; }
            double h = p[cel[j]] / pmax * H;
            linha[j] = (h >= r - 0.5) ? '#' : ' ';
        }
        linha[W] = '\0';
        printf("|%s\n", linha);
    }
    for (int j = 0; j < W; j++) linha[j] = '-';
    for (int i = 0; i <= N; i++) {
        int j = (int)(x[i] / L0 * W);
        if (j >= 0 && j < W) linha[j] = (i == N) ? '[' : '|';
    }
    linha[W] = '\0';
    printf("+%s\n", linha);
    printf(" malha: '|' = nos   '[' = pistao   '.' = regiao atras do pistao\n");
    fflush(stdout);
}

int main(int argc, char **argv)
{
    int    N      = (argc > 1) ? atoi(argv[1]) : 50;
    double alpha  = (argc > 2) ? atof(argv[2]) : 1.0;
    double up     = (argc > 3) ? atof(argv[3]) : -100.0;
    double tfinal = (argc > 4) ? atof(argv[4]) : 0.002;
    double cfl    = (argc > 5) ? atof(argv[5]) : 0.5;
    int    ascii  = (argc > 6) ? atoi(argv[6]) : 1;

    const double L0 = 1.0, rho0 = 1.2, p0 = 1.0e5;

    if (N < 3 || alpha < 0.0 || alpha > 1.0 || tfinal <= 0.0 || cfl <= 0.0) {
        fprintf(stderr, "Parametros invalidos.\n");
        return 1;
    }

    /* grandezas nodais (vertices) */
    double *x  = vetor(N+1), *u  = vetor(N+1), *M  = vetor(N+1);
    double *ut = vetor(N+1), *uL = vetor(N+1), *xL = vetor(N+1);
    double *xn = vetor(N+1), *F  = vetor(N+1), *FE = vetor(N+1);
    double *Pm = vetor(N+1);
    /* grandezas de celula */
    double *m   = vetor(N), *rho = vetor(N), *e   = vetor(N), *p  = vetor(N);
    double *V   = vetor(N), *q   = vetor(N), *et  = vetor(N), *pit = vetor(N);
    double *VL  = vetor(N), *rhoL = vetor(N), *eL = vetor(N), *GU = vetor(N);

    /* condicao inicial: gas em repouso, malha uniforme */
    for (int i = 0; i <= N; i++) { x[i] = L0 * i / N; u[i] = 0.0; }
    u[N] = up;
    double massa0 = 0.0;
    for (int c = 0; c < N; c++) {
        V[c] = x[c+1] - x[c];
        rho[c] = rho0; p[c] = p0;
        e[c] = p0 / ((GAMA - 1.0) * rho0);
        m[c] = rho0 * V[c];
        massa0 += m[c];
    }

    CRIAR_DIR("saida");
    FILE *fm = fopen("saida/malha.dat", "w");
    if (!fm) { fprintf(stderr, "Nao foi possivel criar saida/\n"); return 1; }

    double t = 0.0, t_prox = 0.0, dt_saida = tfinal / NQUADROS;
    int passo = 0, quadro = 0, nao_conv = 0;
    long iter_tot = 0;
    double pmax_g = p0, pmin_g = p0, rmax_g = rho0, rmin_g = rho0;

    while (t < tfinal * (1.0 - 1e-12)) {
        if (t >= t_prox - 1e-15) {
            salvar_quadro(quadro++, t, N, x, u, rho, p, e);
            salvar_malha(fm, t, N, x);
            if (ascii) {
                desenhar_ascii(t, passo, N, x, p, fmax(2.5 * p0, 1.05 * pmax_g),
                               alpha, L0);
                DORMIR_MS(40);
            }
            t_prox += dt_saida;
        }

        /* ---- passo de tempo pela condicao CFL (linha 07) ---- */
        double dt = 1e30;
        for (int c = 0; c < N; c++) {
            double cs = sqrt(GAMA * p[c] / rho[c]);
            double vmax = fmax(fabs(u[c]), fabs(u[c+1]));
            dt = fmin(dt, cfl * V[c] / (cs + vmax));
        }
        if (t + dt > tfinal) dt = tfinal - t;

        /* massas nodais (metade de cada celula vizinha) */
        for (int i = 0; i <= N; i++)
            M[i] = 0.5 * ((i > 0 ? m[i-1] : 0.0) + (i < N ? m[i] : 0.0));

        /* ======== FASE 1: Lagrangeana explicita (linhas 09-15) ======== */
        for (int c = 0; c < N; c++) {
            double du = u[c+1] - u[c];
            double cs = sqrt(GAMA * p[c] / rho[c]);
            q[c] = (du < 0.0) ? rho[c] * (CQ*CQ*du*du + CL*cs*fabs(du)) : 0.0;
        }
        ut[0] = 0.0; ut[N] = up;
        for (int i = 1; i < N; i++)
            ut[i] = u[i] - dt * (q[i] - q[i-1]) / M[i];
        for (int c = 0; c < N; c++)
            et[c] = e[c] - dt * q[c] * (u[c+1] - u[c]) / m[c];

        /* ======== FASE 2: pressao implicita (linhas 17-32) ======== */
        memcpy(pit, p, (size_t)N * sizeof(double));
        int it;
        for (it = 0; it < MAX_ITER; it++) {
            passo_lagrangeano(N, dt, up, x, ut, M, pit, uL, xL);
            double maxres = 0.0;
            for (int c = 0; c < N; c++) {
                double Vl = xL[c+1] - xL[c];
                if (Vl <= 0.0) {
                    fprintf(stderr, "Volume Lagrangeano nao positivo (celula %d)."
                            " Reduza o CFL.\n", c);
                    return 1;
                }
                double rl  = m[c] / Vl;                         /* linha 26 */
                double el  = et[c] - pit[c] * (Vl - V[c]) / m[c]; /* linha 27 */
                double Pe  = eos(rl, el);
                double res = pit[c] - Pe;                       /* linha 28 */
                /* derivada aproximada do residuo em relacao a p da celula */
                double D = dt * dt * ((c > 0     ? 1.0 / M[c]   : 0.0) +
                                      (c < N - 1 ? 1.0 / M[c+1] : 0.0));
                double dres = 1.0 + (GAMA - 1.0) * (Vl - V[c]) / Vl
                            + D * ((GAMA - 1.0) * pit[c] + Pe) / Vl;
                pit[c] -= OMEGA * res / dres;                   /* linha 29 */
                maxres = fmax(maxres, fabs(res) / fabs(Pe));
            }
            if (maxres < TOL) break;
        }
        iter_tot += (it < MAX_ITER) ? it + 1 : MAX_ITER;
        if (it == MAX_ITER) nao_conv++;

        passo_lagrangeano(N, dt, up, x, ut, M, pit, uL, xL);
        for (int c = 0; c < N; c++) {
            VL[c] = xL[c+1] - xL[c];
            if (VL[c] <= 0.0) { fprintf(stderr, "Malha invertida.\n"); return 1; }
            rhoL[c] = m[c] / VL[c];
            eL[c]   = et[c] - pit[c] * (VL[c] - V[c]) / m[c];
        }

        /* ======== FASE 3: rezoneamento (linhas 34-42) ======== */
        xn[0] = xL[0];                    /* parede: segue o contorno      */
        xn[N] = xL[N];                    /* pistao: segue o contorno      */
        for (int i = 1; i < N; i++) {
            double x_unif = xn[0] + (double)i * (xn[N] - xn[0]) / N;
            xn[i] = (1.0 - alpha) * xL[i] + alpha * x_unif;
        }

        /* advecao conservativa por celula doadora (linhas 44-50)
         * F[i] = massa transferida da celula i para a celula i-1
         * atraves da face i, devido ao volume varrido xn - xL      */
        F[0] = F[N] = FE[0] = FE[N] = 0.0;
        for (int i = 1; i < N; i++) {
            double dV = xn[i] - xL[i];
            int doador = (dV > 0.0) ? i : i - 1;
            F[i]  = rhoL[doador] * dV;
            FE[i] = F[i] * eL[doador];
        }

        /* remapeamento do momento nodal (linha 51): fluxo de massa nos
         * centros das celulas, velocidade do no doador                */
        for (int c = 0; c < N; c++) {
            double G = 0.5 * (F[c] + F[c+1]);   /* do no c+1 para o no c */
            GU[c] = (G > 0.0) ? G * uL[c+1] : G * uL[c];
        }
        for (int i = 1; i < N; i++)
            Pm[i] = M[i] * uL[i] + GU[i] - GU[i-1];

        for (int c = 0; c < N; c++) {
            double m_novo = m[c] - F[c] + F[c+1];
            double E_novo = m[c] * eL[c] - FE[c] + FE[c+1];
            m[c]   = m_novo;
            e[c]   = E_novo / m_novo;
            V[c]   = xn[c+1] - xn[c];
            rho[c] = m[c] / V[c];
            p[c]   = eos(rho[c], e[c]);
        }
        for (int i = 1; i < N; i++)
            u[i] = Pm[i] / (0.5 * (m[i-1] + m[i]));
        u[0] = 0.0; u[N] = up;
        memcpy(x, xn, (size_t)(N + 1) * sizeof(double));

        for (int c = 0; c < N; c++) {
            pmax_g = fmax(pmax_g, p[c]);   pmin_g = fmin(pmin_g, p[c]);
            rmax_g = fmax(rmax_g, rho[c]); rmin_g = fmin(rmin_g, rho[c]);
        }
        t += dt;
        passo++;
    }

    salvar_quadro(quadro++, t, N, x, u, rho, p, e);
    salvar_malha(fm, t, N, x);
    if (ascii) desenhar_ascii(t, passo, N, x, p, fmax(2.5 * p0, 1.05 * pmax_g),
                              alpha, L0);
    fclose(fm);

    FILE *fi = fopen("saida/info.gp", "w");
    if (fi) {
        fprintf(fi, "NF = %d\nTF = %g\nN = %d\nALPHA = %g\nVP = %g\n",
                quadro, tfinal, N, alpha, up);
        fprintf(fi, "PMIN = %g\nPMAX = %g\nRMIN = %g\nRMAX = %g\n",
                0.95 * pmin_g / 1e3, 1.05 * pmax_g / 1e3,
                0.95 * rmin_g, 1.05 * rmax_g);
        fclose(fi);
    }

    /* ---------------- resumo e validacao ---------------- */
    double massa = 0.0;
    for (int c = 0; c < N; c++) massa += m[c];
    printf("\n=== Resumo ===\n");
    printf("passos: %d   iteracoes medias de pressao: %.1f   sem convergencia: %d\n",
           passo, (double)iter_tot / passo, nao_conv);
    printf("conservacao de massa: erro relativo = %.2e\n",
           fabs(massa - massa0) / massa0);

    double c1 = sqrt(GAMA * p0 / rho0);
    double a  = (GAMA + 1.0) * fabs(up) / (2.0 * c1);
    double Ms = 0.5 * (a + sqrt(a * a + 4.0));
    double Ws = Ms * c1;
    double p2 = p0 * (1.0 + 2.0 * GAMA / (GAMA + 1.0) * (Ms * Ms - 1.0));
    double r2 = rho0 * (GAMA + 1.0) * Ms * Ms / ((GAMA - 1.0) * Ms * Ms + 2.0);
    double xs = L0 - Ws * t;

    if (up < 0.0 && xs > 0.05 * L0) {
        double xm = 0.5 * (xs + x[N]);
        int cm = 0, cs_num = -1;
        for (int c = 0; c < N; c++)
            if (fabs(0.5 * (x[c] + x[c+1]) - xm) <
                fabs(0.5 * (x[cm] + x[cm+1]) - xm)) cm = c;
        for (int c = 0; c < N && cs_num < 0; c++)
            if (p[c] > 0.5 * (p0 + p2)) cs_num = c;
        printf("\nComparacao com a solucao exata (choque de pistao):\n");
        printf("                     exato        ALE\n");
        printf("pressao [kPa]     %8.2f   %8.2f\n", p2 / 1e3, p[cm] / 1e3);
        printf("densidade [kg/m3] %8.4f   %8.4f\n", r2, rho[cm]);
        if (cs_num >= 0)
            printf("posicao choque[m] %8.4f   %8.4f\n", xs,
                   0.5 * (x[cs_num] + x[cs_num+1]));
        printf("Mach do choque = %.3f   velocidade = %.1f m/s\n", Ms, Ws);
    } else {
        printf("\nO choque ja refletiu na parede: comparacao analitica omitida.\n");
    }

    return 0;
}