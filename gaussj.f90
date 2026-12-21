! 期末考第1題：Gauss-Jordan 消去法求 4x4 反矩陣，並以 A*A^-1 = I 驗算
program gaussj_inverse
  implicit none
  integer, parameter :: n = 4
  double precision :: a(n,n), aug(n,2*n), ainv(n,n), prod(n,n), tmp(2*n), p, f, err
  integer :: i, j, k, piv

  ! 自訂 4x4 矩陣 A
  a = transpose(reshape([ 4.d0, 1.d0, 2.d0, 0.d0, &
                          1.d0, 5.d0, 1.d0, 2.d0, &
                          2.d0, 1.d0, 6.d0, 1.d0, &
                          0.d0, 2.d0, 1.d0, 7.d0 ], [n,n]))

  ! 建立增廣矩陣 [A | I]
  aug = 0.d0
  aug(:,1:n) = a
  do i = 1, n
    aug(i,n+i) = 1.d0
  end do

  do k = 1, n
    ! 部分選主元：找第 k 欄絕對值最大的列
    piv = k
    do i = k+1, n
      if (abs(aug(i,k)) > abs(aug(piv,k))) piv = i
    end do
    if (abs(aug(piv,k)) < 1.d-12) stop 'matrix is singular'
    if (piv /= k) then
      tmp = aug(k,:); aug(k,:) = aug(piv,:); aug(piv,:) = tmp
    end if
    ! 主元列正規化為 1
    p = aug(k,k)
    aug(k,:) = aug(k,:) / p
    ! 消去其他所有列（Gauss-Jordan：上下都消）
    do i = 1, n
      if (i /= k) then
        f = aug(i,k)
        aug(i,:) = aug(i,:) - f * aug(k,:)
      end if
    end do
  end do

  ainv = aug(:,n+1:2*n)

  print '(A)', '原矩陣 A：'
  do i = 1, n; print '(4F10.4)', (a(i,j), j=1,n); end do
  print '(/,A)', '反矩陣 A^-1：'
  do i = 1, n; print '(4F12.6)', (ainv(i,j), j=1,n); end do

  prod = matmul(a, ainv)
  print '(/,A)', '驗算 A * A^-1：'
  do i = 1, n; print '(4F12.6)', (prod(i,j), j=1,n); end do

  err = 0.d0
  do i = 1, n
    do j = 1, n
      if (i == j) then
        err = max(err, abs(prod(i,j) - 1.d0))
      else
        err = max(err, abs(prod(i,j)))
      end if
    end do
  end do
  print '(/,A,ES10.3)', '與單位矩陣最大誤差 = ', err
end program gaussj_inverse
