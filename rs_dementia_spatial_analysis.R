# ==============================================================================
# PROTÓTIPO: ANÁLISE ESPACIAL DE DEMÊNCIAS E SAÚDE MENTAL NO RS
# Unidade de Análise: Municípios do Rio Grande do Sul (RS)
# ==============================================================================

# 0. Instalação e Carregamento de Pacotes
pacotes <- c("tidyverse", "sf", "tmap", "leaflet", "geobr", "spdep", "remotes")
instalados <- pacotes %in% rownames(installed.packages())
if(any(!instalados)) install.packages(pacotes[!instalados])

# O pacote microdatasus não está no CRAN, precisa ser instalado via GitHub
if(!"microdatasus" %in% rownames(installed.packages())){
  remotes::install_github("rfsaldanha/microdatasus")
}

library(tidyverse)
library(sf)
library(tmap)
library(leaflet)
library(geobr)
library(spdep)
library(microdatasus)

# ==============================================================================
# 1. DOWNLOAD E PREPARAÇÃO DOS DADOS (Ano Base: 2022)
# ==============================================================================

# A. Dados de Mortalidade (SIM-DO) para o RS
# Foco: Alzheimer (G30) e Demências (F00-F03)
dados_sim_rs <- fetch_datasus(year_start = 2022, year_end = 2022, uf = "RS", information_system = "SIM-DO") %>%
  process_sim()

# B. Dados de Internações (SIH-RD) para o RS (Workaround Robusto)
# Foco: Transtornos de Humor/Depressão (F32, F33)

cat("Iniciando download robusto do SIH-RD (Mês a Mês)...\n")
dados_sih_lista <- list()

for(m in 1:12) {
  cat("Processando mês", m, "de 2022...\n")
  
  # Baixa um único mês de cada vez
  df_mes <- tryCatch({
    fetch_datasus(year_start = 2022, month_start = m, year_end = 2022, month_end = m, 
                  uf = "RS", information_system = "SIH-RD")
  }, error = function(e) {
    message("Erro isolado no mês ", m, " (ignorado): ", e$message)
    return(NULL)
  })
  
  # Se o download funcionou, selecionamos SÓ o que importa e forçamos para texto
  if(!is.null(df_mes) && nrow(df_mes) > 0) {
    df_mes_limpo <- df_mes %>%
      select(any_of(c("MUNIC_RES", "DIAG_PRINC"))) %>%
      mutate(
        MUNIC_RES = as.character(MUNIC_RES),
        DIAG_PRINC = as.character(DIAG_PRINC)
      )
    
    dados_sih_lista[[m]] <- df_mes_limpo
  }
}

# Agora sim, unimos todos os meses de forma 100% segura
dados_sih_rs <- bind_rows(dados_sih_lista)

cat("\nSucesso! Total de internações capturadas:", nrow(dados_sih_rs), "\n")

# C. Malha Municipal do RS (geobr)
malha_rs <- read_municipality(code_muni = "RS", year = 2022, showProgress = FALSE) %>%
  mutate(code_muni = as.character(substr(code_muni, 1, 6))) # Ajuste para 6 dígitos (padrão DATASUS)

# ==============================================================================
# 2. LIMPEZA E AGREGAÇÃO POR MUNICÍPIO
# ==============================================================================

cat("Agregando dados de Mortalidade (SIM)...\n")
agg_sim <- dados_sim_rs %>%
  filter(!is.na(CODMUNRES)) %>%
  mutate(
    CODMUNRES = as.character(substr(CODMUNRES, 1, 6)),
    # Filtra CID-10 para Doença de Alzheimer (G30) e Demências (F00-F03)
    is_demencia = if_else(str_detect(CAUSABAS, "^G30|^F00|^F01|^F02|^F03"), 1, 0)
  ) %>%
  group_by(CODMUNRES) %>%
  summarise(
    total_obitos = n(),
    obitos_demencia = sum(is_demencia, na.rm = TRUE),
    prop_mortalidade_demencia = (obitos_demencia / total_obitos) * 100
  )

cat("Agregando dados de Internações (SIH)...\n")
agg_sih <- dados_sih_rs %>%
  filter(!is.na(MUNIC_RES)) %>%
  mutate(
    MUNIC_RES = as.character(substr(MUNIC_RES, 1, 6)),
    # Filtra CID-10 para Episódio Depressivo e Transtorno Depressivo Recorrente (F32, F33)
    is_depressao = if_else(str_detect(DIAG_PRINC, "^F32|^F33"), 1, 0)
  ) %>%
  group_by(MUNIC_RES) %>%
  summarise(
    total_internacoes = n(),
    internacoes_depressao = sum(is_depressao, na.rm = TRUE),
    # Taxa por 1000 internações para dar um número mais robusto
    prop_internacao_depressao = (internacoes_depressao / total_internacoes) * 1000
  )

# ==============================================================================
# 3. INTEGRAÇÃO ESPACIAL
# ==============================================================================

cat("Realizando o Join Espacial com a malha do RS...\n")
mapa_dados <- malha_rs %>%
  left_join(agg_sim, by = c("code_muni" = "CODMUNRES")) %>%
  left_join(agg_sih, by = c("code_muni" = "MUNIC_RES")) %>%
  mutate(
    # Substitui NAs por 0 nos municípios que não tiveram nenhum caso registrado
    prop_mortalidade_demencia = replace_na(prop_mortalidade_demencia, 0),
    prop_internacao_depressao = replace_na(prop_internacao_depressao, 0)
  )

cat("Sucesso! O dataset espacial tem", nrow(mapa_dados), "municípios prontos para o mapa.\n")

# ==============================================================================
# 4. AUTOCORRELAÇÃO ESPACIAL (Índice de Moran)
# ==============================================================================

cat("Calculando matriz de vizinhança e Índice de Moran...\n")

# Criando a matriz de vizinhança (critério Queen - bordas e vértices)
vizinhos <- poly2nb(mapa_dados, queen = TRUE)
pesos_espaciais <- nb2listw(vizinhos, style = "W", zero.policy = TRUE)

# Teste de Moran para a Mortalidade por Demência
moran_demencia <- moran.test(mapa_dados$prop_mortalidade_demencia, 
                             listw = pesos_espaciais, 
                             zero.policy = TRUE)

cat("\n--- RESULTADO: ÍNDICE DE MORAN GLOAL (DEMÊNCIA) ---\n")
print(moran_demencia)


# ==============================================================================
# 5. MAPA INTERATIVO (Leaflet)
# ==============================================================================

cat("\nGerando mapa interativo no Leaflet...\n")

# O Leaflet exige projeção WGS84 (EPSG:4326)
mapa_dados_wgs84 <- st_transform(mapa_dados, crs = 4326)

# Definindo paleta de cores (Mortalidade por Demência)
paleta_leaflet <- colorNumeric(palette = "YlOrRd", 
                               domain = mapa_dados_wgs84$prop_mortalidade_demencia)

# Montando o HTML do Popup (exatamente como você fazia nos seus scripts anteriores)
labels_interativas <- sprintf(
  "<strong>Município: </strong>%s<br/>
  <strong>%% Óbitos Demência: </strong>%g%%<br/>
  <strong>Int. Depressão (por mil): </strong>%g",
  mapa_dados_wgs84$name_muni, 
  round(mapa_dados_wgs84$prop_mortalidade_demencia, 2),
  round(mapa_dados_wgs84$prop_internacao_depressao, 2)
) %>% lapply(htmltools::HTML)

# Renderizando o mapa
mapa_final <- leaflet(mapa_dados_wgs84) %>%
  addProviderTiles(providers$CartoDB.Positron) %>%
  addPolygons(
    fillColor = ~paleta_leaflet(prop_mortalidade_demencia),
    weight = 1,
    opacity = 1,
    color = "white",
    fillOpacity = 0.8,
    highlightOptions = highlightOptions(
      weight = 3, color = "#666", fillOpacity = 1, bringToFront = TRUE
    ),
    label = labels_interativas,
    labelOptions = labelOptions(
      style = list("font-weight" = "normal", padding = "3px 8px"), 
      textsize = "14px", direction = "auto"
    )
  ) %>%
  addLegend(
    pal = paleta_leaflet, 
    values = ~prop_mortalidade_demencia, 
    opacity = 0.8, 
    title = "% Óbitos<br>Demência", 
    position = "bottomright"
  )

# Chama o mapa para o Viewer do RStudio
mapa_final