/*!
 * @file OpenFIRE_Scope_Decoder.h
 * @brief Decoder of the video slices and roll rotation of the scope
 * @n CPP Decoder of the video slices and roll rotation of the scope
 *
 * @copyright alessandro-satanassi, https://github.com/alessandro-satanassi, 2026
 * @copyright GNU Lesser General Public License
 *
 * @author [Alessandro Satanassi](alessandro@cittini.it)
 * @version V1.0
 * @date 2026
 */

#pragma once

#include <stdint.h>

// ===================================================================================
// VIDEO FORMAT OF THE SCOPE / FORMATO VIDEO DEL MIRINO
// ===================================================================================
// EN: Frame 240x240 in 15 slices of 16 rows, each slice decoded by itself. Bitstream derived from baseline JPEG:
//     4:2:0, MCU 16x16 (Y Y Y Y Cb Cr), standard tables K.1-K.6 of ITU-T T.81, DC predictors reset at every slice,
//     MCU outside the circle omitted, no header, marker or byte stuffing, end of slice padded with bits 1.
//     Output RGB565 with the bytes already in the order of the display (big-endian).
// IT: Frame 240x240 in 15 fasce da 16 righe, ogni fascia si decodifica da sola. Bitstream derivato dal JPEG baseline:
//     4:2:0, MCU 16x16 (Y Y Y Y Cb Cr), tabelle standard K.1-K.6 di ITU-T T.81, predittori DC azzerati a ogni fascia,
//     MCU fuori dal cerchio omessi, niente intestazione, marker o byte stuffing, fine fascia riempita con bit 1.
//     Uscita RGB565 con i byte gia' nell'ordine del display (big-endian).
#define SCOPE_DEC_W          240
#define SCOPE_DEC_H          240
#define SCOPE_DEC_SLICES     15
#define SCOPE_DEC_SLICE_H    16
#define SCOPE_DEC_MARGIN     4     // bytes 0xFF that the receiver puts after the data / byte 0xFF che chi riceve mette dopo i dati

// EN: Called after every MCU: the video module uses it to start the next output slice on the DMA.
// IT: Chiamata dopo ogni MCU: il modulo video la usa per far partire sul DMA la fascia di uscita successiva.
typedef void (*ScopeDecIdleFn)(void);

// EN: Tables (Huffman, fast AC, colour, clamp, circle). Once at power on.
// IT: Tabelle (Huffman, AC veloce, colore, clamp, cerchio). Una volta all'accensione.
void scopeDecInit();

// ===================================================================================
// FRAME IN YCbCr / FRAME IN YCbCr
// ===================================================================================
// EN: Frame kept as it arrives: only the coded MCU, in YCbCr 4:2:0 (201 MCU x 384 bytes = 75 KB instead of the
//     115 KB of the RGB565 frame), in pieces of any size. Every MCU = Y 16x16, Cb 8x8, Cr 8x8. The colour is made
//     by the rotation, with the same tables and the same pixels as the RGB565 path.
// IT: Frame tenuto come arriva: solo gli MCU codificati, in YCbCr 4:2:0 (201 MCU x 384 byte = 75 KB invece dei
//     115 KB del frame RGB565), a pezzi di qualunque misura. Ogni MCU = Y 16x16, Cb 8x8, Cr 8x8. Il colore lo fa
//     la rotazione, con le stesse tabelle e gli stessi pixel del percorso RGB565.
#define SCOPE_DEC_MCU_BYTES  384
#define SCOPE_DEC_MCU_TABLE  (SCOPE_DEC_SLICES * 16)

// EN: Coded MCU of the frame (SCOPE_DEC_MCU_CODED with the 240x240 circle): the frame needs scopeDecMcuCount() x
//     SCOPE_DEC_MCU_BYTES bytes.
// IT: MCU codificati del frame (SCOPE_DEC_MCU_CODED col cerchio 240x240): il frame vuole scopeDecMcuCount() x
//     SCOPE_DEC_MCU_BYTES byte.
#define SCOPE_DEC_MCU_CODED  201
uint16_t scopeDecMcuCount();

// EN: Table of the 15 x 15 MCU of the frame (mcu[my * 16 + mx], rows of 16 for a shift instead of a multiplication).
//     The frame can be in pieces (any free memory): piece i holds count[i] coded MCU, in order of slice and column.
//     A not coded MCU points to a black MCU, never written. Once, after the pieces are allocated.
// IT: Tabella dei 15 x 15 MCU del frame (mcu[my * 16 + mx], righe da 16 per uno scorrimento invece di una moltiplicazione).
//     Il frame puo' essere a pezzi (qualunque memoria libera): il pezzo i tiene count[i] MCU codificati, in ordine di
//     fascia e colonna. Un MCU non codificato punta a un MCU nero, mai scritto. Una volta, dopo l'allocazione dei pezzi.
void scopeDecMcuTable(uint8_t *const *piece, const uint8_t *count, uint8_t nPiece, uint8_t **mcu);

// EN: Decodes a slice straight into the frame MCU. If invalid, the caller blacks it out with scopeDecBlackSliceYcc().
// IT: Decodifica una fascia direttamente negli MCU del frame. Se non valida, chi chiama la rende nera con scopeDecBlackSliceYcc().
bool scopeDecSliceYcc(const uint8_t *data, uint16_t len, uint8_t sy, uint8_t q, uint8_t *const *mcu, ScopeDecIdleFn idle);

// EN: Black slice sy of the frame (Y 0, Cb and Cr 128: RGB565 0 as in the RGB565 path).
// IT: Fascia sy del frame nera (Y 0, Cb e Cr 128: RGB565 0 come nel percorso RGB565).
void scopeDecBlackSliceYcc(uint8_t sy, uint8_t *const *mcu);

// EN: Output bands of 8 rows (half the memory of the 16-row slices for the DMA buffers), window as wide as the
//     visible circle in those rows.
// IT: Fasce di uscita da 8 righe (meta' memoria delle fasce da 16 righe per i buffer del DMA), finestra larga quanto
//     il cerchio visibile in quelle righe.
#define SCOPE_ROT_BAND_H     8
#define SCOPE_ROT_BANDS      (SCOPE_DEC_H / SCOPE_ROT_BAND_H)   // 30
uint16_t scopeRotBandX(uint8_t band);
uint16_t scopeRotBandW(uint8_t band);

struct ScopeRotation {
  int32_t c, s;   // cos and sin in 16.16 / coseno e seno in 16.16
  uint32_t recipU, recipV;
};

// EN: Prepare the transform once per angle, then rotate each output band into display-order RGB565.
// IT: Prepara la trasformazione una volta per angolo, poi ruota ciascuna fascia in RGB565 nell'ordine del display.
ScopeRotation scopeRotPrepare(int angle);
void scopeRotBandYcc(const uint8_t *const *mcu, uint8_t band, const ScopeRotation &rotation, uint16_t *out);
