# DFT em tempo real: média móvel, FFT e análise de sinal de tensão

[![Abrir no Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Iucasoa/pds-dft-tempo-real/blob/main/dft_tempo_real.ipynb)
![Python](https://img.shields.io/badge/Python-3-3776AB?logo=python&logoColor=white)
![Jupyter](https://img.shields.io/badge/Jupyter-Notebook-F37626?logo=jupyter&logoColor=white)

Projeto em Python que implementa **do zero** e **em tempo real (amostra a amostra)** uma média móvel, uma FFT radix-2, uma DFT deslizante com janela de Hann, o cálculo de SNR e estimadores de frequência por derivada de fase. Os algoritmos são aplicados a um sinal real de tensão da rede elétrica.

Este repositório acompanha o artigo **"Estimação em Tempo Real de Fasores, Frequência e Conteúdo Harmônico de Tensão por DFT Janelada: Uma Implementação Amostra a Amostra Orientada a Sistemas Embarcados"**. O PDF do artigo está na pasta [`artigo/`](artigo/), e o sinal de tensão analisado está em [`Sinal_Tensao.mat`](Sinal_Tensao.mat). Todos os números e figuras do artigo podem ser reproduzidos com o notebook deste repositório.

## Resultados em destaque

| Item | Resultado |
|---|---|
| Frequência de amostragem do registro | **10 kHz**, deduzida por detecção de passagens por zero (o `.mat` não informa) |
| Fundamental (FFT) | **≈ 59,92 Hz**, com 126,6 V RMS |
| Harmônicas significativas | 2ª, 3ª, **5ª** (a mais forte, 1,1 % da fundamental), 7ª, 17ª e 19ª |
| Distorção harmônica total (DHT) | **≈ 1,3 %** |
| SNR | **≈ 31,1 dB** (SINAD ≈ 30,4 dB) |
| Frequência de amostragem recomendada | **15 360 Hz** (256 amostras por ciclo) para medição e qualidade de energia; 7680 Hz é a menor taxa síncrona que atende aos critérios |
| Eventos detectados | afundamento de tensão de 0,855 p.u. em ≈ 7,9 s e elevação de 1,178 p.u. em ≈ 21,9 s |
| Frequência fundamental por dφ/dt | **≈ 59,92 Hz** (confere com FFT e passagens por zero) |
| Frequência da 3ª harmônica por dφ/dt | **≈ 179,9 Hz** (f₃/f₁ ≈ 3,00) |
| Atraso das estimativas | fasor ≈ 25 ms, frequência fundamental ≈ 50 ms, frequência da 3ª harmônica ≈ 0,55 s |

## Regras seguidas

- **Tempo real:** cada algoritmo é uma classe com o método `processa(x_n)`. Ela recebe uma amostra por vez, guarda o histórico em buffers circulares de tamanho fixo e devolve uma saída por amostra.
- **Sem funções prontas:** média móvel, FFT radix-2, DFT, janela de Hann, SNR, *unwrap* de fase, interpolação de pico e estimadores de frequência foram escritos à mão. O NumPy entra só para vetores e aritmética básica.
- **Exceções:** `scipy.io.loadmat` apenas lê o arquivo `.mat`, e `np.fft.fft` aparece numa única célula que verifica a FFT implementada (erro máximo de 5·10⁻¹⁴).

## O que o notebook faz

### Parte 1: média móvel

Média móvel recursiva, que custa 2 somas e 1 divisão por amostra, qualquer que seja M:

```
S[n] = S[n-1] + x[n] - x[n-M]        y[n] = S[n] / M
```

Foi testada com M = 5, 28 e 83. A resposta em frequência foi calculada à mão pela definição, e o notebook mostra que M ≈ fs/180 zera a 3ª harmônica e M ≈ fs/60 zera a fundamental. Com M = 83, a média móvel passa a funcionar como detector de distúrbios.

![Média móvel em tempo real](figuras/q1_media_movel.png)

![Resposta em frequência da média móvel](figuras/q1_resposta_em_frequencia.png)

### Parte 2: análise do sinal `Sinal_Tensao.mat`

O registro tem 269 503 amostras de tensão de fase. Antes das etapas, o notebook trata uma amostra NaN (mantendo a última válida) e descobre a frequência de amostragem pelo período medido em cada ciclo.

**(a) Espectro com FFT.** FFT iterativa de Cooley–Tukey com janela de Hann, 50 % de sobreposição e média de potência dos quadros. A resolução é de 0,305 Hz e o pico da fundamental é refinado por interpolação parabólica.

![Espectro de amplitude](figuras/q2a_espectro_fft.png)

**(b) SNR.** Calculada pelo teorema de Parseval: fundamental em f₁ ± 5 Hz contra todo o resto, sem DC e sem as harmônicas 2 a 6. Quadro a quadro, ela varia de 25 a 40 dB e cai nos trechos com transitórios.

**(c) Frequência de amostragem.** Três critérios foram avaliados: Nyquist, sincronismo (número inteiro de amostras por ciclo, que elimina o vazamento espectral) e eficiência (potência de 2 por ciclo, adequada à FFT radix-2). Na DFT de um ciclo de uma senoide pura, o erro de amplitude cai de 0,10 % (a 10 kHz) para 0,000 % com taxa síncrona. A menor taxa que atende aos três critérios é 7680 Hz (128 amostras por ciclo). Para medição e qualidade de energia, porém, a recomendada é **15 360 Hz (256 amostras por ciclo)**, a taxa usada na prática em sistemas de potência, que também dá mais folga ao filtro anti-aliasing. Para proteção, o padrão é 4800 Hz (80 amostras por ciclo). O registro analisado não foi reamostrado: a janela de N = 500 amostras (exatamente 3 ciclos a 10 kHz) mantém a análise síncrona.

**(d) Módulo e fase por DFT deslizante.** Janela de Hann com N = 500 amostras (exatamente 3 ciclos), calculada só nos bins de interesse (k = 3 para 60 Hz e k = 9 para 180 Hz). O método foi validado antes com um sinal sintético de frequências conhecidas.

![Módulo e fase](figuras/q2d_modulo_e_fase.png)

**(e) Frequência fundamental.** Estimada por f = (1/2π)·dφ/dt, usando a média móvel da parte 1 como suavizador. O resultado (59,917 Hz) bate com a FFT (59,916 Hz) e com as passagens por zero (59,94 Hz).

**(f) Frequência da 3ª harmônica.** Como ela vale só ≈ 0,2 % da fundamental, a fase sofre *cycle slips* quando fica no nível do ruído, e a derivada de uma amostra dá um resultado errado (≈ 178,3 Hz). A correção foi derivar a fase relativa num intervalo de 500 amostras e aplicar o `wrap` à diferença total, com média móvel de 1 s e mediana final. O resultado é 179,9 Hz.

![Estimativa da frequência da 3ª harmônica](figuras/q2f_terceira_harmonica.png)

## Blocos de código

| Bloco | Função |
|---|---|
| `rodar_em_tempo_real(sinal, bloco)` | Passa o sinal ao bloco, uma amostra por vez |
| `MediaMovel(M)` | Média móvel recursiva com buffer circular |
| `BufferCircular(N)` | Guarda as últimas N amostras e as devolve em ordem, sem copiar dados |
| `fft_radix2(x)` | FFT iterativa de Cooley–Tukey |
| `janela_hann(N)` | Janela de Hann |
| `AnalisadorFFT` | Espectro médio em tempo real, com sobreposição |
| `DFTJanelaDeslizante` | Módulo e fase de bins escolhidos, a cada amostra |
| `EstimadorFrequencia` / `EstimadorFrequenciaIntervalo` | Frequência por derivada de fase |
| `DetectorPassagemZero` | Estimativa da frequência de amostragem do registro |

## Como executar

**No Google Colab:** clique no botão "Abrir no Colab" no topo e vá em *Ambiente de execução → Executar tudo*. Na parte 2, o notebook baixa o `Sinal_Tensao.mat` direto deste repositório. Se não houver acesso à internet, ele pede o upload do arquivo.

**Localmente:**

```bash
git clone https://github.com/Iucasoa/pds-dft-tempo-real.git
cd pds-dft-tempo-real
pip install -r requirements.txt
jupyter notebook dft_tempo_real.ipynb
```

O `Sinal_Tensao.mat` já vem junto no clone, na mesma pasta do notebook.

O notebook já está salvo com todas as saídas, então dá para ver gráficos e resultados sem executar nada.

## Estrutura do repositório

```
.
├── dft_tempo_real.ipynb   # notebook completo, com saídas
├── Sinal_Tensao.mat       # sinal de tensão analisado na parte 2
├── artigo/                # artigo em PDF
├── figuras/               # gráficos usados neste README
├── requirements.txt
└── README.md
```

## Dados

**`Sinal_Tensao.mat`:** registro de tensão de fase da rede elétrica, com 269 503 amostras (≈ 27 s), guardado na variável `Tensao_fase`. O arquivo não informa a frequência de amostragem; o notebook a deduz como 10 kHz. Há uma amostra NaN no registro, tratada no início da parte 2.

Para ler o sinal fora do notebook:

```python
import scipy.io as sio
v = sio.loadmat("Sinal_Tensao.mat")["Tensao_fase"].ravel()
```

**Sinal da parte 1:** a senoide de 60 Hz amostrada a 5 kHz (5 períodos) é gerada dentro do próprio notebook, então não precisa de arquivo.

## Artigo

A pasta [`artigo/`](artigo/) traz o artigo completo, em PDF, no formato de conferência do IEEE, e as figuras usadas nele em [`artigo/figuras/`](artigo/figuras/). Nas figuras do artigo, os módulos dos fasores aparecem em valor eficaz.

## Autores

- João Lucas Oliveira de Andrade, Engenharia de Computação, UFERSA
- Carlos Henrique de Queiroz, Engenharia de Computação, UFERSA
