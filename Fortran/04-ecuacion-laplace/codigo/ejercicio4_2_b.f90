program ejercicio4_2_b
        use modulo_laplace
        use modulo_leer
        implicit none

        integer::n,max_iter,i,j,iter_final,nparam
        real(8)::L,TOL,h
        real(8),allocatable::V(:,:),parametros(:)
        logical::convergencia
        integer::x1,x2,y1_sup,y1_inf

        call leer_filas_reales("entrada4_2_b.dat",parametros,nparam)
        if(nparam<4)then
                print*, "Error "
                stop
        end if
        L=parametros(1)
        n=int(parametros(2))
        TOL=parametros(3)
        max_iter=int(parametros(4))
        allocate(V(n+1,n+1))
        V=0.0d0
        h=L/n

        !Condicion frontera
        do i=1,n+1
         V(i,1)=0.0d0
         V(i,n+1)=0.0d0
         V(1,i)=0.0d0
         V(n+1,i)=0.0d0
        end do

        !Las placas
        x1=n/8
        x2=(7*n)/8
        y1_sup=(5*n)/8
        y1_inf=3*n/8

        do i=x1,x2
         V(i,y1_sup)=100.0d0
         V(i,y1_inf)=-100.0d0
        end do

        call laplace_fijos(V, n, L, TOL, max_iter, iter_final, convergencia, x1, x2, y1_sup, y1_inf)

        if(convergencia)then
                print*,"Convergencia en ",iter_final,"iteraciones"
        else
                print*,"No convergio"
        end if

        open(unit=10,file="4_2_b.dat",status="replace")
        do j=n+1,1,-1
         do i=1,n+1
          write(10,*) (i-1)*h, (j-1)*h, V(i,j)
         end do
         write(10,*)
        end do
        close(10)
end program ejercicio4_2_b


