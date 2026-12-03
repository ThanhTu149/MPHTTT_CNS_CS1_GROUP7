# Câu hỏi bảo vệ

1. **Vì sao nhiều relay có thể làm BER xấu hơn ở SNR thấp?** Tổng công suất cố định. Chia cho nhiều nút làm SNR chặng đầu thấp đi và làm giảm xác suất relay được phép phát lại.
2. **SC và MRC khác nhau ở đâu?** SC dùng một nhánh có SNR tức thời tốt nhất. MRC cộng các tín hiệu đã bù pha với trọng số kênh, do đó SNR đầu ra là tổng SNR của các nhánh hợp lệ.
3. **Vì sao QPSK trùng 4-QAM?** Sau chuẩn hóa năng lượng, hai chòm sao tương đương qua xoay pha. Mã Gray có cùng cấu trúc khoảng cách Hamming giữa các điểm tương ứng.
4. **Thí nghiệm theo khung giả định CRC thế nào?** Bộ phát hiện lý tưởng loại mọi khung có ký hiệu sai. Kênh giữ cố định trong khung. CRC thật có thêm bit kiểm tra và có khả năng lọt lỗi.
5. **Vì sao không thấy marker ở BER rất thấp?** 100 lỗi ở BER (10^{-12}) cần khoảng (10^{14}) bit. CSV phân biệt điểm bỏ qua do BER quá thấp và điểm đo thực tế nhưng có 0 lỗi.
6. **Vì sao hai bộ kênh ở Fig. 6 hoặc một hiện thực Fig. 7 cần chú thích?** Ở Fig. 6, các độ lợi trung bình của bộ i.i.d. đều cao hơn. Ở Fig. 7, kết quả phụ thuộc hiện thực độ lợi và hai bộ kết hợp phải dùng cùng hiện thực.
