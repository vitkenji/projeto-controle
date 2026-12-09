# Projeto Final – Controle 1

8 de dezembro de 2026

Alunos: Vitor Kenji Zoppo Yamada e Adryan Castro Feres

Para a nossa equipe, os parâmetros fornecidos são $K = 160$, $a = 8$ e $b = 20$, o que define a planta:

$$G(s) = \frac{160}{s(s+8)(s+20)} = \frac{160}{s^3 + 28s^2 + 160s}$$

As especificações de projeto para o item (b) são $K_v = 10\text{ s}^{-1}$, margem de ganho $MG \ge 30\text{ dB}$ e margem de fase $MF \ge 80^\circ$.

## Item (a)

### Lugar das Raízes

A função de transferência $G(s)$ tem $n = 3$ polos em malha aberta ($s = 0$, $s = -8$ e $s = -20$) e nenhum zero finito ($m = 0$). Considerando a equação característica $1 + K_a G(s) = 0$:

Os segmentos do eixo real que pertencem ao lugar das raízes são os intervalos $(-\infty, -20]$ e $[-8, 0]$, onde há um número ímpar de polos à direita. Como $n - m = 3$, existem três assíntotas com centroide e ângulos dados por:

$$\sigma_a = \frac{0 - 8 - 20}{3 - 0} = -9,33$$

$$\theta_q = \frac{(2q + 1)180^\circ}{3}, \quad q = 0, 1, 2 \implies 60^\circ,\ 180^\circ,\ 300^\circ$$

Para encontrar o ponto de partida do eixo real, derivamos o denominador em relação a $s$:

$$\frac{d}{ds}(s^3 + 28s^2 + 160s) = 3s^2 + 56s + 160 = 0$$

As raízes dessa equação são $s = -15,15$ e $s = -3,52$. Como $-15,15$ não pertence a nenhum ramo real do LGR, o único ponto de partida válido é $s = -3,52$ (dentro de $[-8, 0]$). O ganho correspondente nesse ponto é:

$$K = -\frac{(-3,52)^3 + 28(-3,52)^2 + 160(-3,52)}{160} = 1,62$$

### Critério de Routh-Hurwitz

Para determinar a faixa de estabilidade e o cruzamento com o eixo imaginário, aplicamos o critério de Routh-Hurwitz na equação $s^3 + 28s^2 + 160s + 160K_a = 0$:

| Linha | Coluna 1 | Coluna 2 |
| :---: | :---: | :---: |
| $s^3$ | $1$ | $160$ |
| $s^2$ | $28$ | $160K_a$ |
| $s^1$ | $160 - \dfrac{160}{28}K_a$ | $0$ |
| $s^0$ | $160K_a$ | $0$ |

Para que não haja mudança de sinal na primeira coluna, precisamos de $K_a > 0$ e $160 - \frac{160}{28}K_a > 0$, o que resulta em $0 < K_a < 28$. Assim, o ganho crítico adicional é $K_c = 28$ (ganho total crítico $K_{\text{total}} = 160 \cdot 28 = 4480$).

Substituindo $K_a = 28$ na equação auxiliar da linha $s^2$, obtemos a frequência de cruzamento com o eixo imaginário:

$$28s^2 + 160(28) = 0 \implies s^2 = -160 \implies s = \pm j\sqrt{160} = \pm j12,65\text{ rad/s}$$

![Diagrama de Lugar das Raízes de G(s)](item_a_LGR.png)

### Diagrama de Bode e Estabilidade

Na frequência de cruzamento de fase $\omega_{cf} = 12,65\text{ rad/s}$, onde $\angle G(j\omega_{cf}) = -180^\circ$, o módulo da planta vale:

$$|G(j12,65)| = \frac{160}{12,65\sqrt{12,65^2 + 8^2}\sqrt{12,65^2 + 20^2}} = 0,0357$$

Logo, a margem de ganho original é:

$$MG_{\text{orig}} = 20\log_{10}\left(\frac{1}{0,0357}\right) = 28,94\text{ dB}$$

Para a margem de fase, procuramos a frequência de cruzamento de ganho $\omega_{cg}$ em que $|G(j\omega_{cg})| = 1$, encontrando $\omega_{cg} = 0,99\text{ rad/s}$. Calculando a fase nessa frequência:

$$\angle G(j0,99) = -90^\circ - \arctan\left(\frac{0,99}{8}\right) - \arctan\left(\frac{0,99}{20}\right) = -99,90^\circ$$

$$MF_{\text{orig}} = 180^\circ - 99,90^\circ = 80,10^\circ$$

![Diagrama de Bode de G(s)](item_a_Bode.png)

Com base nos dois diagramas, concluímos que o sistema original em malha fechada unitária ($K_a = 1$) é estável, já que o ganho está dentro da faixa $0 < 1 < 28$, ambas as margens são positivas ($MG_{\text{orig}} = 28,94\text{ dB}$ e $MF_{\text{orig}} = 80,10^\circ$) e $\omega_{cg} < \omega_{cf}$. Entretanto, o ganho estático ainda não satisfaz as especificações exigidas no item seguinte.

## Item (b)

### Escolha e Projeto do Controlador

A constante de erro de velocidade da planta sem compensação é:

$$K_{v,\text{orig}} = \lim_{s\to 0} sG(s) = \frac{160}{8 \cdot 20} = 1,00\text{ s}^{-1}$$

Se tentássemos atingir $K_v = 10\text{ s}^{-1}$ apenas multiplicando a planta por um ganho proporcional $K = 10$, a curva de magnitude subiria $20\text{ dB}$, derrubando a margem de ganho para $8,94\text{ dB}$ e a margem de fase para $29,09^\circ$ (muito abaixo dos $30\text{ dB}$ e $80^\circ$ especificados). Como precisamos aumentar bastante o ganho em baixas frequências e, ao mesmo tempo, melhorar a margem de ganho e manter uma margem de fase alta, adotamos um compensador avanço-atraso de fase:

$$C_b(s) = K_{c,b}\left(\frac{s + z_{\text{av}}}{s + p_{\text{av}}}\right)\left(\frac{s + z_{\text{at}}}{s + p_{\text{at}}}\right)$$

Primeiro projetamos a seção de avanço para deslocar a frequência de cruzamento de fase para a direita e aumentar a margem de ganho. Escolhendo $z_{\text{av}} = 1,5$ e $p_{\text{av}} = 2,5$, temos:

$$\alpha = \frac{z_{\text{av}}}{p_{\text{av}}} = \frac{1,5}{2,5} = 0,60$$

$$\phi_m = \arcsin\left(\frac{1 - \alpha}{1 + \alpha}\right) = 14,48^\circ, \qquad \omega_m = \sqrt{z_{\text{av}} p_{\text{av}}} = \sqrt{1,5 \cdot 2,5} = 1,94\text{ rad/s}$$

Associando essa seção à planta, a frequência em que $\angle[G_{\text{av}}(j\omega)G(j\omega)] = -180^\circ$ passa para $\omega_{cf,\text{av}} = 13,69\text{ rad/s}$. Nessa frequência, $|G_{\text{av}}(j13,69)| = 0,9896$ e $|G(j13,69)| = 0,03041$, resultando em $|G_{\text{av}}(j13,69)G(j13,69)| = 0,03009$.

Em seguida, ajustamos o ganho $K_{c,b}$ mirando uma margem de ganho inicial de $30,80\text{ dB}$ ($|L|_{\text{alvo}} = 10^{-30,80/20} = 0,02884$), deixando uma pequena folga para compensar o ligeiro atraso de fase que a rede de atraso ainda introduz em alta frequência:

$$K_{c,b} = \frac{0,02884}{0,03009} = 0,9584$$

Por fim, dimensionamos a seção de atraso para garantir $K_v = 10\text{ s}^{-1}$. Escolhendo o zero em $z_{\text{at}} = 0,10$ (bem abaixo de $\omega_{cg}$ para não prejudicar a fase na região de cruzamento):

$$K_v = K_{c,b}\left(\frac{z_{\text{av}}}{p_{\text{av}}}\right)\left(\frac{z_{\text{at}}}{p_{\text{at}}}\right)K_{v,\text{orig}} = 10 \implies \beta = \frac{z_{\text{at}}}{p_{\text{at}}} = \frac{10}{0,9584 \cdot 0,60 \cdot 1} = 17,39$$

$$p_{\text{at}} = \frac{z_{\text{at}}}{\beta} = \frac{0,10}{17,39} = 0,00575$$

Reunindo os termos, o controlador projetado fica:

$$C_b(s) = 0,9584\left(\frac{s + 1,5}{s + 2,5}\right)\left(\frac{s + 0,10}{s + 0,00575}\right) = \frac{0,9584s^2 + 1,5335s + 0,1438}{s^2 + 2,5058s + 0,01438}$$

### Verificação das Especificações

Avaliando a malha aberta compensada $L_b(s) = C_b(s)G(s)$, obtemos:

- $K_v = \lim_{s\to 0} s C_b(s)G(s) = \dfrac{0,1438}{0,01438} \cdot 1,00 = 10,00\text{ s}^{-1}$ (atende $K_v = 10\text{ s}^{-1}$);
- $MG = 30,67\text{ dB}$ em $\omega_{cf} = 13,59\text{ rad/s}$ (atende $MG \ge 30\text{ dB}$);
- $MF = 83,53^\circ$ em $\omega_{cg} = 0,61\text{ rad/s}$ (atende $MF \ge 80^\circ$).

Como $MG > 0\text{ dB}$, $MF > 0^\circ$ e $\omega_{cg} < \omega_{cf}$, o sistema compensado é estável em malha fechada (os polos de malha fechada ficam em $-20,62$, $-5,46$, $-3,89$, $-0,41$ e $-0,13$, todos no semiplano esquerdo). Na resposta ao degrau unitário em malha fechada, o sistema apresenta tempo de subida $t_r = 2,73\text{ s}$, sobrepasso $M_p = 9,31\%$ e tempo de assentamento $t_s = 23,19\text{ s}$ (critério de $2\%$), valores que servirão de referência para a comparação com os controladores dos itens seguintes.

![Diagrama de Bode Compensado - Item b](item_b_Bode_Compensado.png)

## Item (c)

### Projeto por Alocação de Polos e LGR

Para reproduzir uma resposta transitória rápida e bem amortecida, próxima à do controlador do item (b), sem introduzir zeros no semiplano direito, utilizamos um controlador próprio de primeira ordem:

$$C_c(s) = \frac{b_1 s + b_0}{s + a_0}$$

Como a planta tem grau 3 e o controlador tem grau 1, a malha fechada possui 4 polos, enquanto o controlador oferece 3 parâmetros livres ($a_0, b_1, b_0$). Assim, podemos fixar 3 polos e o quarto fica determinado pela igualdade polinomial. Para manter um tempo de subida próximo ao do item (b) ($t_r = 2,73\text{ s}$) com elevado amortecimento — coerente com a margem de fase acima de $80^\circ$ obtida em (b), que para um sistema de segunda ordem corresponde a $\zeta \approx MF/100 \approx 0,83$ —, escolhemos o par dominante em $s_{1,2} = -0,90 \pm j0,50$, que corresponde a:

$$\omega_n = \sqrt{0,90^2 + 0,50^2} = 1,03\text{ rad/s}, \qquad \zeta = \frac{0,90}{1,03} = 0,87$$

e um terceiro polo bem mais rápido em $s_3 = -7,00$. O polinômio formado por esses três polos é:

$$P_3(s) = (s + 0,90 - j0,50)(s + 0,90 + j0,50)(s + 7) = (s^2 + 1,80s + 1,06)(s + 7) = s^3 + 8,80s^2 + 13,66s + 7,42$$

A equação característica do sistema em malha fechada é $(s + a_0)s(s + 8)(s + 20) + 160(b_1 s + b_0) = 0$. Expandindo os dois lados e igualando a $P_3(s)(s - s_4) = 0$:

$$s^4 + (28 + a_0)s^3 + (160 + 28a_0)s^2 + (160a_0 + 160b_1)s + 160b_0 = s^4 + (8,80 - s_4)s^3 + (13,66 - 8,80s_4)s^2 + (7,42 - 13,66s_4)s - 7,42s_4$$

Comparando os coeficientes de $s^3$ e $s^2$:

$$28 + a_0 = 8,80 - s_4 \implies a_0 = -19,20 - s_4$$

$$160 + 28(-19,20 - s_4) = 13,66 - 8,80s_4 \implies -377,60 - 28s_4 = 13,66 - 8,80s_4 \implies s_4 = -20,38$$

Substituindo $s_4 = -20,38$, obtemos $a_0 = 1,178$. Agora igualamos os termos de $s^1$ e $s^0$:

$$160(1,178) + 160b_1 = 7,42 - 13,66(-20,38) = 285,79 \implies b_1 = 0,608$$

$$160b_0 = -7,42(-20,38) = 151,21 \implies b_0 = 0,945$$

Portanto, o controlador obtido é:

$$C_c(s) = \frac{0,608s + 0,945}{s + 1,178}$$

Ele possui polo em $s = -1,18$ e zero em $s = -0,945/0,608 = -1,55$ (controlador estável e de fase mínima). Como todos os quatro polos de malha fechada ($-0,90 \pm j0,50$, $-7,00$ e $-20,38$) foram posicionados no semiplano esquerdo, o sistema é garantidamente estável.

![Lugar das Raízes com Alocação de Polos - Item c](item_c_LGR_Alocacao_Polos.png)

No lugar das raízes de $C_c(s)G(s)$, observa-se que o polo e o zero do controlador moldam os ramos de modo que, para ganho unitário ($K = 1$), as raízes passem exatamente sobre os quatro polos alocados.

### Comparação com o Item (b)

Em relação ao compensador avanço-atraso, o controlador por alocação de polos elimina a cauda lenta na resposta ao degrau ($t_s = 3,47\text{ s}$ contra $23,19\text{ s}$) e reduz bastante o sobrepasso ($0,59\%$ contra $9,31\%$), mantendo um tempo de subida próximo ($2,20\text{ s}$ contra $2,73\text{ s}$). A desvantagem é que, por ter apenas um polo e um zero, ele não consegue elevar o ganho em baixa frequência sem alterar os polos dominantes, fazendo com que $K_v$ caia para $0,80\text{ s}^{-1}$ e a margem de fase fique em $75,81^\circ$.

## Item (d)

### Projeto do Controlador PID

Adotamos um controlador PID na forma paralela:

$$C_{\text{PID}}(s) = K_p + \frac{K_i}{s} + K_d s = \frac{K_d s^2 + K_p s + K_i}{s}$$

Como o integrador do PID se soma ao polo na origem da planta, o sistema passa a ser do Tipo 2, o que garante $K_v = \infty$ e erro nulo em regime permanente tanto para degrau quanto para rampa.

A equação característica em malha fechada é:

$$s^2(s+8)(s+20) + 160(K_d s^2 + K_p s + K_i) = s^4 + 28s^3 + (160 + 160K_d)s^2 + 160K_p s + 160K_i = 0$$

Repare que o coeficiente de $s^3$ não depende dos ganhos do PID, então a soma dos quatro polos de malha fechada é fixa em $-28$. Para conseguir uma resposta transitória comparável à do item (b) e, ao mesmo tempo, conter o sobrepasso adicional induzido pelos zeros do PID, escolhemos três polos reais negativos em $s_1 = -0,55$, $s_2 = -0,85$ e $s_3 = -8,00$ (este último cancelando o polo da planta em $-8$). O quarto polo fica automaticamente determinado por:

$$s_4 = -28 - (-0,55 - 0,85 - 8,00) = -18,60$$

Expandindo o polinômio desejado:

$$P_4(s) = (s + 0,55)(s + 0,85)(s + 8)(s + 18,60) = s^4 + 28s^3 + 186,51s^2 + 220,76s + 69,56$$

Igualando coeficiente a coeficiente com a equação característica:

$$160 + 160K_d = 186,51 \implies K_d = 0,1657$$

$$160K_p = 220,76 \implies K_p = 1,3797$$

$$160K_i = 69,56 \implies K_i = 0,4348$$

Na forma padrão (ideal) com constantes de tempo $C_{\text{PID}}(s) = K_p\left(1 + \frac{1}{T_i s} + T_d s\right)$, isso corresponde a $T_i = K_p/K_i = 3,17\text{ s}$ e $T_d = K_d/K_p = 0,12\text{ s}$. Calculando as raízes do numerador $0,1657s^2 + 1,3797s + 0,4348 = 0$, encontramos os dois zeros do controlador em $z_1 = -8,00$ e $z_2 = -0,33$.

### Verificação e Comparação com o Item (b)

Todos os quatro polos de malha fechada foram alocados no semiplano esquerdo ($-0,55$, $-0,85$, $-8,00$ e $-18,60$), garantindo a estabilidade do sistema. Na resposta ao degrau, o PID resulta em $t_r = 1,03\text{ s}$, $M_p = 14,10\%$ e $t_s = 8,08\text{ s}$.

Comparando com o item (b), o PID responde mais rápido na subida ($1,03\text{ s}$ contra $2,73\text{ s}$), assenta em menos de um terço do tempo ($8,08\text{ s}$ contra $23,19\text{ s}$) e ainda zera o erro à rampa ($K_v = \infty$). Por outro lado, o zero em $-0,33$, bem próximo à origem, acentua o pico inicial e eleva o sobrepasso para $14,10\%$ (contra $9,31\%$ em b), além de reduzir a margem de fase para $72,55^\circ$.

## Item (e)

### Modelo em Espaço de Estados e Controlabilidade

Representando a planta $G(s) = \frac{160}{s^3 + 28s^2 + 160s}$ na forma canônica controlável ($\dot{\mathbf{x}} = \mathbf{A}\mathbf{x} + \mathbf{B}u$, $y = \mathbf{C}\mathbf{x}$), temos:

$$\mathbf{A} = \begin{bmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ 0 & -160 & -28 \end{bmatrix}, \quad \mathbf{B} = \begin{bmatrix} 0 \\ 0 \\ 1 \end{bmatrix}, \quad \mathbf{C} = \begin{bmatrix} 160 & 0 & 0 \end{bmatrix}$$

Para verificar se é possível alocar livremente os polos por realimentação de estado, montamos a matriz de controlabilidade $\mathcal{M}_c = [\mathbf{B} \;\; \mathbf{A}\mathbf{B} \;\; \mathbf{A}^2\mathbf{B}]$:

$$\mathcal{M}_c = \begin{bmatrix} 0 & 0 & 1 \\ 0 & 1 & -28 \\ 1 & -28 & 624 \end{bmatrix}$$

Como $\det(\mathcal{M}_c) = -1 \neq 0$, a matriz tem posto completo igual a 3 e o sistema é controlável.

### Cálculo dos Ganhos $\mathbf{K}$ e $N_r$

Adotando a lei de controle $u(t) = -\mathbf{K}\mathbf{x}(t) + N_r r(t)$, escolhemos os mesmos polos dominantes do item (c), $s_{1,2} = -0,90 \pm j0,50$, junto de um terceiro polo bem mais rápido em $s_3 = -12,0$ (mais de dez vezes distante da parte real dominante, de modo a não alterar a dinâmica principal). O polinômio característico desejado é:

$$P_3(s) = (s^2 + 1,80s + 1,06)(s + 12) = s^3 + 13,80s^2 + 22,66s + 12,72$$

Com a matriz em malha fechada $\mathbf{A} - \mathbf{B}\mathbf{K}$, a equação característica fica:

$$\det(s\mathbf{I} - (\mathbf{A} - \mathbf{B}\mathbf{K})) = s^3 + (28 + k_3)s^2 + (160 + k_2)s + k_1$$

Igualando os coeficientes ao polinômio $P_3(s)$ (resultado idêntico ao obtido pela fórmula de Ackermann e pelo comando `place` no MATLAB):

$$k_1 = 12,72$$

$$160 + k_2 = 22,66 \implies k_2 = -137,34$$

$$28 + k_3 = 13,80 \implies k_3 = -14,20$$

Logo, $\mathbf{K} = \begin{bmatrix} 12,72 & -137,34 & -14,20 \end{bmatrix}$.

Para que o sistema apresente erro nulo em regime permanente para entrada degrau unitário, ajustamos o ganho de pré-compensação $N_r$ de modo que o ganho CC em malha fechada seja igual a 1:

$$N_r = -\frac{1}{\mathbf{C}(\mathbf{A} - \mathbf{B}\mathbf{K})^{-1}\mathbf{B}} = \frac{12,72}{160} = 0,0795$$

### Verificação e Comparação com o Item (b)

Os autovalores de $\mathbf{A} - \mathbf{B}\mathbf{K}$ coincidem exatamente com os polos desejados ($-0,90 \pm j0,50$ e $-12,0$), assegurando estabilidade e resposta suave ao degrau ($t_r = 2,70\text{ s}$, $M_p = 0,35\%$ e $t_s = 4,39\text{ s}$).

Diferente do compensador do item (b), a realimentação de estado não introduz zeros finitos na malha fechada, o que explica o sobrepasso praticamente nulo ($0,35\%$ contra $9,31\%$) e o assentamento muito mais rápido ($4,39\text{ s}$ contra $23,19\text{ s}$), mantendo praticamente o mesmo tempo de subida. Vale notar que $k_2$ e $k_3$ são negativos porque os polos originais da planta ($-8$ e $-20$) eram mais rápidos que os polos dominantes escolhidos. Na prática, esse método exige acesso a todos os estados (ou o projeto de um observador para estimar as derivadas da saída) e, sem um integrador adicional, o sistema se comporta como Tipo 0 em relação à referência, não rastreando entradas em rampa com erro finito constante.

## Item (f)

A figura a seguir compara a resposta ao degrau unitário em malha fechada para os quatro controladores projetados.

![Comparação das Respostas ao Degrau Unitário - Item f](item_f_Comparacao_Degrau.png)

A tabela abaixo resume as métricas obtidas para cada controlador:

| Controlador | $t_r$ (s) | Sobrepasso $M_p$ (%) | $t_s$ – 2% (s) | $e_{ss}$ (Degrau) | $K_v$ ($\text{s}^{-1}$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| (b) Domínio da Frequência (Avanço-Atraso) | $2,73$ | $9,31$ | $23,19$ | $0,00$ | $10,00$ |
| (c) Alocação de Polos (FT / LGR) | $2,20$ | $0,59$ | $3,47$ | $0,00$ | $0,80$ |
| (d) Controlador PID | $1,03$ | $14,10$ | $8,08$ | $0,00$ | $\infty$ |
| (e) Realimentação de Estado | $2,70$ | $0,35$ | $4,39$ | $0,00$ | N/A (Tipo 0) |

### Análise Comparativa e Escolha do Melhor Controlador

Observando as curvas e os valores da tabela, o controlador PID (item d) é o mais rápido na subida ($t_r = 1,03\text{ s}$), mas também o que apresenta maior sobrepasso ($14,10\%$) por conta do zero próximo à origem ($z_2 = -0,33$). Já os controladores por alocação de polos (item c) e por realimentação de estado (item e) entregam respostas muito limpas, com sobrepasso abaixo de $1\%$ ($0,59\%$ e $0,35\%$) e tempos de assentamento curtos ($3,47\text{ s}$ e $4,39\text{ s}$). O compensador avanço-atraso (item b) apresenta o maior tempo de subida ($2,73\text{ s}$) e uma cauda de acomodação bem longa ($t_s = 23,19\text{ s}$), efeito típico do par polo-zero lento da rede de atraso ($p_{\text{at}} = -0,00575$, $z_{\text{at}} = -0,10$) usado para elevar $K_v$.

Na nossa opinião, a escolha do melhor controlador depende do critério principal da aplicação, mas considerando o enunciado como um todo, o controlador no domínio da frequência (item b) é o mais adequado por ser o único que atende simultaneamente às três especificações exigidas ($K_v = 10\text{ s}^{-1}$, $MG \ge 30\text{ dB}$ e $MF \ge 80^\circ$), oferecendo boa robustez e precisão de velocidade. Caso o foco principal fosse apenas a qualidade da resposta transitória ao degrau (sem a restrição de erro à rampa), o destaque ficaria com a realimentação de estado (item e) ou com a alocação de polos via função de transferência (item c), já que ambos praticamente eliminam o sobrepasso e estabilizam em poucos segundos — sendo o item (c) ainda mais simples de implementar por não exigir medição ou estimação dos estados internos.
